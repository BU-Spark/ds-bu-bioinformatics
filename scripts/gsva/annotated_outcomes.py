"""Screen CampLab GSVA modules against all annotated clinical endpoints."""
import argparse
import json
from pathlib import Path

from lifelines.utils import concordance_index
import numpy as np
import pandas as pd
from scipy import __version__ as scipy_version
from scipy.stats import false_discovery_control, mannwhitneyu

from outcomes import LEGACY, clinical_endpoint, digest, fit_module, lifelines_version

STATUS = "recorded_status"
SURVIVAL = "time_to_event"
STATUS_THRESHOLD = 0.30
SURVIVAL_THRESHOLD = 0.20
MIN_GROUP = 5
SUPPORTED_GROUP = 10
Q_LIMIT = 0.05
EXTRA_ENDPOINTS = {
    "cpgea-public-v1": {
        "bone_metastasis": ("source__Bone Metastasis", {"NO": 0, "YES": 1}),
    },
}
LIMITS = {
    "belfast-v1": "Endpoint timing validation and ordinary Cox approval pending",
    "cpgea-public-v1": "Public secondary derivative; label status without verified follow-up",
    "dkfz-eopc-public-recovery-v1": "Public subset; follow-up time unit unverified",
    "erho-v1": "Nested case-control sampling; source metastatic-event label",
    "karnes-v1": "Case-cohort design; linked outcomes unavailable",
    "nakagawa-v1": "Nested case-control sampling; no scored modules",
    "sboner-v2": "Outcome-selected lethal/indolent cohort; OS is also subject to this selection",
    "sun-v1": "Source recurrence classes without verified time-to-event",
    "moscow-v1": "Source recurrence label with no verified follow-up",
}


def endpoints(clinical, snapshot):
    for column in clinical:
        if column.endswith("_event") and "__" not in column:
            name = column.removesuffix("_event")
            if not clinical[column].dropna().isin([0, 1]).all():
                raise ValueError(f"{snapshot}/{name}: non-binary canonical event")
            yield name, column, clinical[column]
    for name, (column, mapping) in EXTRA_ENDPOINTS.get(snapshot, {}).items():
        raw = clinical[column].astype("string").str.strip().str.upper()
        if not raw.dropna().isin(mapping).all():
            raise ValueError(f"{snapshot}/{name}: unexpected source label")
        yield name, column, raw.map(mapping)


def status_fit(score, event):
    cases, controls = score[event.eq(1)], score[event.eq(0)]
    test = mannwhitneyu(cases, controls, alternative="two-sided", method="auto")
    auc = test.statistic / (len(cases) * len(controls))
    return {"fit_status": "ok", "ordering_probability": auc,
            "effect": 2 * auc - 1, "p_value": test.pvalue}


def survival_fit(score, outcome):
    centered = (score - score.mean()) / score.std()
    result = fit_module(outcome.assign(score=centered))
    # A higher score is treated as predicting earlier events, before learning any direction.
    # lifelines expects higher predictions to correspond to longer survival.
    c = concordance_index(outcome.months, -score, outcome.event)
    return {**result, "ordering_probability": c, "effect": 2 * c - 1}


def load_selection(path):
    if path is None:
        return None
    rows = pd.read_csv(path, dtype=str, keep_default_na=False)
    if not {"snapshot", "sample_id"} <= set(rows) or rows.empty:
        raise ValueError("--training-samples requires nonempty snapshot,sample_id columns")
    if rows[["snapshot", "sample_id"]].eq("").any().any() or rows[["snapshot", "sample_id"]].duplicated().any():
        raise ValueError("Empty or duplicate training sample identifiers")
    return {name: set(group.sample_id) for name, group in rows.groupby("snapshot")}


def screen_flags(result):
    result["q_within_endpoint"] = np.nan
    result["q_across_method"] = np.nan
    p = result.p_value.fillna(1)
    for _, group in result.groupby(["snapshot", "endpoint", "method"], sort=False):
        result.loc[group.index, "q_within_endpoint"] = false_discovery_control(p[group.index])
    for _, group in result.groupby("method", sort=False):
        result.loc[group.index, "q_across_method"] = false_discovery_control(p[group.index])
    result.loc[result.p_value.isna(), ["q_within_endpoint", "q_across_method"]] = np.nan
    result["passes_effect_threshold"] = result.fit_status.eq("ok") & result.effect.abs().ge(result.effect_threshold)
    result["passes_within_endpoint_fdr"] = result.q_within_endpoint.le(Q_LIMIT)
    result["passes_method_fdr"] = result.q_across_method.le(Q_LIMIT)
    result["effect_and_fdr"] = (
        result.passes_effect_threshold & result.passes_within_endpoint_fdr & result.passes_method_fdr
    )
    result["ph_flag"] = result.ph_test_p.lt(.05)
    result["survival_model_candidate"] = (
        result.effect_and_fdr & result.method.eq(SURVIVAL) & ~result.low_support
        & result.ph_test_p.notna() & ~result.ph_flag
    )
    return result


def report(audit, result, selection):
    lines = ["# CampLab GSVA annotated-outcome screen", "",
             f"Reviewed **{audit.snapshot.nunique()} studies and {len(audit)} annotated study–endpoint combinations**. "
             f"Tested **{len(result):,} module–endpoint pairs** across {result.snapshot.nunique()} studies, "
             f"with {int(result.fit_status.eq('ok').sum()):,} successful tests. "
             f"**{int(result.effect_and_fdr.sum())}** passed the effect and both FDR criteria. "
             f"**{int(result.survival_model_candidate.sum())}** met the survival shortlist rules.", "",
             "Higher positive effects indicate higher scores in recorded cases or earlier events, depending on the method. "
             "Negative effects indicate the reverse direction. Each study is analyzed separately.", "",
             f"- Time-to-event: Cox p-value and signed concordance `2C - 1`. Screen at **|2C − 1| ≥ {SURVIVAL_THRESHOLD:.2f}**. "
             "Positive values correspond to higher scores ranking earlier events.",
             f"- Recorded status: two-sided Mann–Whitney and rank-biserial correlation. Screen at **|r| ≥ {STATUS_THRESHOLD:.2f}**. "
             "Recorded non-events can reflect shorter follow-up or outcome-dependent sampling.",
             f"- Evidence flag: effect passes the threshold and BH q ≤ {Q_LIMIT:.2f} both within the study/endpoint and across tests "
             "using the same method. Fewer than ten records in either outcome group is flagged as low support.", "",
             "## Every annotated endpoint", "",
             "| Study | Outcome | Analysis | Events / other in analysis | Tested | Effect threshold | Effect + FDR | Survival shortlist |",
             "|---|---|---|---:|---:|---:|---:|---:|"]
    counts = result.groupby(["snapshot", "endpoint"]).agg(
        tested=("module", "size"), effect=("passes_effect_threshold", "sum"),
        evidence=("effect_and_fdr", "sum"), shortlist=("survival_model_candidate", "sum"))
    for row in audit.itertuples():
        key = (row.snapshot, row.endpoint)
        tested, effect, evidence, shortlist = counts.loc[key].tolist() if key in counts.index else (0, 0, 0, 0)
        sizes = f"{row.analysis_events} / {row.analysis_other}" if tested else "—"
        lines.append(f"| {row.snapshot} | {row.endpoint.upper()} | {row.decision} | {sizes} | "
                     f"{tested} | {effect} | {evidence} | {shortlist} |")
    lines.extend(["", "## Lead results by study and outcome", "",
                  "The table shows the strongest absolute effect per study and endpoint among modules that passed the effect and both FDR screens.", "",
                  "| Study | Outcome | Module | Annotation | Signed effect | Method-wide q |",
                  "|---|---|---|---|---:|---:|"])
    selected = result.loc[result.effect_and_fdr].copy()
    selected["absolute_effect"] = selected.effect.abs()
    leads = selected.sort_values("absolute_effect", ascending=False).drop_duplicates(["snapshot", "endpoint"])
    for row in leads.sort_values(["snapshot", "endpoint"]).itertuples():
        annotation = str(row.annotation).replace("|", "/")
        lines.append(f"| {row.snapshot} | {row.endpoint.upper()} | {row.module} | {annotation} | "
                     f"{row.effect:+.3f} | {row.q_across_method:.3g} |")
    lines.extend(["", "## Prediction handoff", "",
                  ("This run uses the supplied training sample list for outcome screening."
                   if selection is not None else "This run screens all available outcomes and is for discovery."),
                  "Re-run feature screening inside each training fold, or freeze hypotheses and evaluate in an independent cohort. "
                  "The training-sample option restricts outcomes used here. A separate fold-aware or externally frozen scoring transform "
                  "is needed for inductive prediction because the saved GSVA scores use a cohort-level expression reference.",
                  "The survival shortlist applies the evidence, sample-support and proportional-hazards filters. "
                  "Recorded-status hits are study-specific label associations and require a target and sampling design that match the prediction task. "
                  "The estimates are univariable. For disease-specific survival, deaths from other causes are handled "
                  "as censored under the deposited endpoint coding. The result estimates a cause-specific hazard association.", "",
                  "L60 retains its workbook annotation, which remains unresolved. No cohorts are pooled.", ""])
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gsva", type=Path, default=Path("data/analysis/camplab-gsva-v3"))
    parser.add_argument("--clinical", type=Path, default=Path("data/full-validation-all/processed"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--training-samples", type=Path)
    args = parser.parse_args()
    selection = load_selection(args.training_samples)
    summary = pd.read_csv(args.gsva / "cohort_summary.csv")
    coverage = pd.read_csv(args.gsva / "module_coverage.csv")
    if not summary.snapshot.is_unique or coverage[["snapshot", "module"]].duplicated().any():
        raise ValueError("Duplicate cohort or coverage identifiers")
    if selection is not None and not set(selection).issubset(summary.snapshot):
        raise ValueError("Unknown training cohort")
    sources = [Path(__file__), Path(__file__).with_name("outcomes.py"),
               args.gsva / "cohort_summary.csv", args.gsva / "module_coverage.csv",
               args.gsva / "validation.json", args.gsva / "manifest.json"]
    if args.training_samples:
        sources.append(args.training_samples)
    recovery_manifest = args.clinical.parent / 'recovery_manifest.json'
    if recovery_manifest.exists():
        sources.append(recovery_manifest)
    result_rows, audit_rows = [], []
    for study in summary.itertuples():
        name = study.snapshot
        clinical_path = args.clinical / name / "clinical.csv"
        metadata_path = clinical_path.with_name("metadata.json")
        score_path = args.gsva / "cohorts" / name / "gsva_scores.csv"
        sources.extend([clinical_path, metadata_path, score_path])
        clinical = pd.read_csv(clinical_path, dtype={"sample_id": str, "patient_id": str}, low_memory=False)
        score = pd.read_csv(score_path, dtype={"sample_id": str}, index_col="sample_id")
        if (clinical.sample_id.isna().any() or not clinical.sample_id.is_unique
                or clinical.patient_id.isna().any() or not clinical.patient_id.is_unique
                or score.index.isna().any() or not score.index.is_unique
                or len(score) != study.profiles or set(clinical.sample_id) != set(score.index)):
            raise ValueError(f"{name}: nonunique patient or unmatched clinical/score identifiers")
        clinical = clinical.set_index("sample_id").loc[score.index]
        annotations = coverage.query("snapshot == @name and status == 'scored'").set_index("module")
        if set(annotations.index) != set(score.dropna(axis=1, how="all")) or len(annotations) != study.scored_modules:
            raise ValueError(f"{name}: score coverage mismatch")
        if not np.isfinite(score[annotations.index].to_numpy()).all():
            raise ValueError(f"{name}: invalid score in a scored module")
        if selection is not None:
            ids = selection.get(name, set())
            if not ids.issubset(score.index):
                raise ValueError(f"{name}: unknown training sample IDs")
            score = score.loc[score.index.isin(ids)]
            clinical = clinical.loc[score.index]
        meta = json.loads(metadata_path.read_text())
        allowed = bool(meta.get("analysis_policy", {}).get("ordinary_cox_allowed", name in LEGACY))
        if name == "sboner-v2":
            allowed = False
        for endpoint, source, event in endpoints(clinical, name):
            event = event.dropna().astype(int)
            time = (clinical_endpoint(clinical, endpoint)
                    if f"{endpoint}_eligible" in clinical else pd.DataFrame(columns=["months", "event"]))
            event_count = int(event.sum())
            time_events = int(time.event.sum())
            time_other = len(time) - time_events
            method, data = None, None
            limit = LIMITS.get(name, "")
            if meta.get('clinical_recovery'):
                limit = 'Public expression/outcome subset; exact patient linkage and source duration units verified'
            if not len(score):
                decision = "No selected training rows"
            elif not len(event):
                decision = "No linked outcome labels"
            elif annotations.empty:
                decision = "No scored modules"
            elif allowed and min(time_events, time_other) >= MIN_GROUP:
                method, data, decision = SURVIVAL, time, "Time-to-event"
            elif min(event_count, len(event) - event_count) >= MIN_GROUP:
                method, data, decision = STATUS, event, "Recorded status"
                if not limit:
                    limit = "Follow-up insufficient for the time-to-event screen"
            else:
                decision = "Fewer than five records in one outcome group"
            n = len(data) if method else 0
            events = int(time_events if method == SURVIVAL else event_count) if method else 0
            audit_rows.append({"snapshot": name, "endpoint": endpoint, "source_column": source,
                               "known_status": len(event), "known_events": event_count,
                               "time_eligible": len(time), "time_eligible_events": time_events,
                               "ordinary_cox_allowed": allowed, "scored_modules": len(annotations),
                               "decision": decision, "analysis_events": events, "analysis_other": n-events,
                               "interpretation_limit": limit})
            if method is None:
                continue
            print(f"{name}/{endpoint}: {method}, {events}/{n} cases or events, {len(annotations)} modules", flush=True)
            threshold = SURVIVAL_THRESHOLD if method == SURVIVAL else STATUS_THRESHOLD
            for module, annotation in annotations.iterrows():
                values = score.loc[data.index, module]
                if values.nunique() < 2:
                    fit = {"fit_status": "constant", "p_value": np.nan, "effect": np.nan}
                elif method == SURVIVAL:
                    fit = survival_fit(values, time)
                else:
                    fit = status_fit(values, event)
                result_rows.append({"snapshot": name, "endpoint": endpoint, "module": module, "method": method,
                                    "annotation": annotation.annotation, "coverage_fraction": annotation.coverage_fraction,
                                    "n": n, "events": events, "other": n-events, "effect_threshold": threshold,
                                    "low_support": min(events, n-events) < SUPPORTED_GROUP,
                                    "interpretation_limit": limit, **fit})
    if not result_rows:
        raise ValueError("No cohort–endpoint pairs met the screening requirements")
    result = pd.DataFrame(result_rows)
    for optional in ("ph_test_p", "p_value", "effect"):
        if optional not in result:
            result[optional] = np.nan
    result = screen_flags(result)
    audit = pd.DataFrame(audit_rows)
    if audit[["snapshot", "endpoint"]].duplicated().any() or result[["snapshot", "endpoint", "module"]].duplicated().any():
        raise ValueError("Duplicate screened endpoint or module")
    args.out.mkdir(parents=True, exist_ok=False)
    audit.to_csv(args.out / "endpoint_audit.csv", index=False)
    result.to_csv(args.out / "all_associations.csv", index=False)
    result.loc[result.passes_effect_threshold].to_csv(args.out / "threshold_hits.csv", index=False)
    result.loc[result.effect_and_fdr].to_csv(args.out / "evidence_hits.csv", index=False)
    result.loc[result.survival_model_candidate].to_csv(args.out / "survival_candidates.csv", index=False)
    (args.out / "report.md").write_text(report(audit, result, selection))
    manifest = {"thresholds": {STATUS: STATUS_THRESHOLD, SURVIVAL: SURVIVAL_THRESHOLD},
                "minimum_per_group": MIN_GROUP, "low_support_below_per_group": SUPPORTED_GROUP,
                "fdr_threshold": Q_LIMIT, "screened_training_rows_only": selection is not None,
                "source_label_mappings": EXTRA_ENDPOINTS, "restricted_designs": LIMITS,
                "software": {"lifelines": lifelines_version, "scipy": scipy_version,
                             "pandas": pd.__version__, "numpy": np.__version__},
                "input_sha256": {str(path): digest(path) for path in sources}}
    (args.out / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print(f"Completed {len(result):,} association tests for {len(audit)} annotated endpoints.", flush=True)


if __name__ == "__main__":
    main()
