"""Test within-cohort associations of frozen GSVA scores with clinical outcomes."""
import argparse
import hashlib
import json
from pathlib import Path
import warnings

from lifelines import CoxPHFitter, __version__ as lifelines_version
from lifelines.exceptions import ConvergenceError, ConvergenceWarning
from lifelines.statistics import proportional_hazard_test
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

PRIMARY = {
    "cambridge-v2": "bcr", "cit-fullsource-v1": "bcr", "long-v1": "bcr",
    "mortensen-v1": "bcr", "stockholm-v1": "bcr", "taylor-v2": "dfs",
    "tcga-prad-v2": "pfi",
}
LEGACY = {"cambridge-v2", "stockholm-v1", "taylor-v2", "tcga-prad-v2"}
MIN_EVENTS = 10


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def add_qvalues(results):
    results["q_within_cohort_endpoint"] = np.nan
    results["q_across_primary_tests"] = np.nan
    primary = results.analysis.eq("primary")
    p = results.p_value.fillna(1)
    results.loc[primary, "q_across_primary_tests"] = false_discovery_control(p[primary])
    for _, group in results.groupby(["snapshot", "endpoint", "analysis"], sort=False):
        results.loc[group.index, "q_within_cohort_endpoint"] = false_discovery_control(p[group.index])
    q_columns = ["q_within_cohort_endpoint", "q_across_primary_tests"]
    results.loc[results.p_value.isna(), q_columns] = np.nan
    return results


def clinical_endpoint(clinical, endpoint):
    flag = clinical[f"{endpoint}_eligible"].astype(str).str.lower()
    if not flag.isin(["true", "false"]).all():
        raise ValueError(f"{endpoint}: invalid eligibility flag")
    eligible = clinical.loc[flag.eq("true")]
    time = pd.to_numeric(eligible[f"{endpoint}_months"], errors="raise")
    event = pd.to_numeric(eligible[f"{endpoint}_event"], errors="raise")
    if (not eligible[f"{endpoint}_time_unit"].eq("months").all()
            or not np.isfinite(time).all() or not time.gt(0).all()
            or not event.isin([0, 1]).all()):
        raise ValueError(f"{endpoint}: invalid eligible endpoint record")
    return pd.DataFrame({"months": time, "event": event.astype(int)}, index=eligible.index)


def fit_module(frame):
    try:
        with warnings.catch_warnings(record=True) as captured:
            warnings.simplefilter("always", ConvergenceWarning)
            fitted = CoxPHFitter().fit(frame, duration_col="months", event_col="event")
        messages = [str(item.message).splitlines()[0] for item in captured
                    if issubclass(item.category, ConvergenceWarning)]
        estimate = fitted.summary.loc["score"]
        fields = ["coef", "se(coef)", "exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%", "p"]
        if not np.isfinite(estimate[fields].astype(float)).all() or estimate["se(coef)"] <= 0:
            return {"fit_status": "failed", "fit_note": "Nonfinite estimate or invalid standard error"}
        if messages:
            return {"fit_status": "failed", "fit_note": " | ".join(messages)}
    except (ConvergenceError, FloatingPointError, np.linalg.LinAlgError) as error:
        return {"fit_status": "failed", "fit_note": str(error).splitlines()[0]}
    ph = proportional_hazard_test(fitted, frame, time_transform="rank").summary.loc["score", "p"]
    return {
        "fit_status": "ok", "fit_note": "", "log_hr": estimate["coef"],
        "standard_error": estimate["se(coef)"], "hr": estimate["exp(coef)"],
        "ci_low": estimate["exp(coef) lower 95%"], "ci_high": estimate["exp(coef) upper 95%"],
        "p_value": estimate["p"], "ph_test_p": ph,
        "concordance_in_sample": fitted.concordance_index_,
    }


def prepare_covariates(clinical, outcome):
    values = clinical.loc[outcome.index, ["age", "gleason_score"]].apply(pd.to_numeric, errors="raise")
    if values.isna().any().any() or not values.age.between(18, 110).all() or not values.gleason_score.between(6, 10).all():
        raise ValueError("TCGA adjusted model requires verified age and Gleason in all primary records")
    return pd.DataFrame({
        "age_per_10_years": values.age / 10,
        "gleason_8_to_10": values.gleason_score.ge(8).astype(int),
    }, index=outcome.index)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gsva", type=Path, default=Path("data/analysis/camplab-gsva-v3"))
    parser.add_argument("--clinical", type=Path, default=Path("data/full-validation-all/processed"))
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    run = args.gsva
    summary = pd.read_csv(run / "cohort_summary.csv")
    assert len(summary) == 20
    coverage = pd.read_csv(run / "module_coverage.csv", usecols=[
        "snapshot", "module", "category", "annotation", "status", "measured_variable_genes", "coverage_fraction",
    ])
    inputs = {str(Path(__file__)): digest(Path(__file__))}
    for path in (run / "cohort_summary.csv", run / "module_coverage.csv"):
        inputs[str(path)] = digest(path)
    audit, results = [], []
    for entry in summary.itertuples():
        snapshot = entry.snapshot
        clinical_file = args.clinical / snapshot / "clinical.csv"
        metadata_file = clinical_file.with_name("metadata.json")
        scores_file = run / "cohorts" / snapshot / "gsva_scores.csv"
        for path in (clinical_file, metadata_file, scores_file):
            inputs[str(path)] = digest(path)
        clinical = pd.read_csv(clinical_file, dtype={"sample_id": str, "patient_id": str}, low_memory=False)
        scores = pd.read_csv(scores_file, dtype={"sample_id": str}, index_col="sample_id")
        if (clinical.sample_id.isna().any() or not clinical.sample_id.is_unique
                or not scores.index.is_unique or set(clinical.sample_id) != set(scores.index)
                or len(scores) != entry.profiles):
            raise ValueError(f"{snapshot}: GSVA-to-clinical sample matching failed")
        clinical = clinical.set_index("sample_id").loc[scores.index]
        metadata = json.loads(metadata_file.read_text())
        policy = metadata.get("analysis_policy", {})
        allowed = policy.get("ordinary_cox_allowed", snapshot in LEGACY) and not snapshot.startswith("sboner")
        labels = coverage.loc[coverage.snapshot.eq(snapshot) & coverage.status.eq("scored")].set_index("module")
        if len(labels) != entry.scored_modules or set(labels.index) != set(scores.dropna(axis=1, how="all").columns):
            raise ValueError(f"{snapshot}: score coverage mismatch")
        endpoints = [c[:-9] for c in clinical if c.endswith("_eligible") and "__" not in c]
        for endpoint in endpoints:
            outcome = clinical_endpoint(clinical, endpoint)
            n = len(outcome)
            events = int(outcome.event.sum())
            candidate = PRIMARY.get(snapshot) == endpoint
            eligible_design = bool(allowed)
            if snapshot.startswith("sboner"):
                reason = "Outcome-selected sampling design"
            elif not n:
                reason = "No eligible time-to-event records"
            elif not eligible_design:
                reason = "Repository sampling-design policy restricts ordinary Cox regression"
            elif not candidate:
                reason = "Outside the selected primary endpoint set"
            elif min(events, n - events) < MIN_EVENTS:
                reason = "Too few events or censored patients for the exploratory screen"
            else:
                reason = "Modeled"
            audit.append((snapshot, endpoint, entry.profiles, n, events, n-events,
                          len(labels), eligible_design, reason))
            if reason != "Modeled":
                continue
            patients = clinical.loc[outcome.index, "patient_id"]
            if patients.isna().any() or not patients.is_unique:
                raise ValueError(f"{snapshot}: nonunique or missing patient identifier")
            print(f"{snapshot}: {endpoint}, {n} records, {events} events, {len(labels)} modules", flush=True)
            covars = prepare_covariates(clinical, outcome) if snapshot == "tcga-prad-v2" else None
            for module, label in labels.iterrows():
                score = scores.loc[outcome.index, module].astype(float)
                sd = score.std()
                if not np.isfinite(score).all() or not np.isfinite(sd) or sd <= 0:
                    raise ValueError(f"{snapshot}: unusable score for {module}")
                frame = outcome.assign(score=(score - score.mean()) / sd)
                detail = {"snapshot": snapshot, "endpoint": endpoint, "module": module,
                          "annotation": label.annotation, "category": label.category, "n": n,
                          "events": events, "censored": n-events, "measured_genes": label.measured_variable_genes,
                          "gene_coverage": label.coverage_fraction, "score_sd": sd}
                results.append({**detail, "analysis": "primary", **fit_module(frame)})
                if covars is not None:
                    results.append({**detail, "analysis": "age_gleason_adjusted", **fit_module(frame.join(covars))})
    audit = pd.DataFrame(audit, columns=["snapshot", "endpoint", "matched_profiles", "eligible",
                                        "events", "censored", "scored_modules", "ordinary_cox_allowed", "decision"])
    modeled = audit.loc[audit.decision.eq("Modeled")]
    if set(zip(modeled.snapshot, modeled.endpoint)) != set(PRIMARY.items()):
        raise ValueError("One or more primary cohort/endpoints did not pass the eligibility gates")
    result = add_qvalues(pd.DataFrame(results))
    audit.to_csv(args.out / "endpoint_audit.csv", index=False)
    result.to_csv(args.out / "cox_associations.csv", index=False)
    bcr = result.loc[result.endpoint.eq("bcr") & result.fit_status.eq("ok")]
    directions = bcr.assign(higher=bcr.log_hr.gt(0), lower=bcr.log_hr.lt(0),
                            within_q05=bcr.q_within_cohort_endpoint.lt(.05))
    directions.groupby(["module", "annotation"], dropna=False).agg(
        cohorts_tested=("snapshot", "size"), higher_hazard=("higher", "sum"),
        lower_hazard=("lower", "sum"), within_cohort_q_below_05=("within_q05", "sum"),
    ).reset_index().to_csv(args.out / "bcr_directions.csv", index=False)
    manifest = {"primary_endpoints": PRIMARY, "minimum_events_and_censors": MIN_EVENTS,
                "adjusted_sensitivity": {"snapshot": "tcga-prad-v2", "covariates": ["age per ten years", "Gleason >=8"]},
                "software": {"lifelines": lifelines_version, "numpy": np.__version__, "pandas": pd.__version__},
                "input_sha256": inputs}
    (args.out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"Finished {len(result)} attempted fits", flush=True)


if __name__ == "__main__":
    main()
