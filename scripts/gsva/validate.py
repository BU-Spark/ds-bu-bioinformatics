"""Validate the saved CampLab GSVA run and generate its QC report."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

from run import LOG1P, sha


def validate_scores(path, source_ids, module_ids, scored, constant):
    scores = pd.read_csv(path, dtype={"sample_id": str}).set_index("sample_id")
    if list(scores.index) != source_ids or list(scores.columns) != module_ids:
        raise ValueError(f"{path}: sample or module order differs from source")
    present = set(scores.columns[scores.notna().all()])
    missing = set(scores.columns[scores.isna().all()])
    if present != scored or missing != set(module_ids) - scored:
        raise ValueError(f"{path}: partial or inconsistent missingness")
    matrix = scores[list(scored)].to_numpy()
    if not np.isfinite(matrix).all() or (np.abs(matrix) > 1 + 1e-10).any():
        raise ValueError(f"{path}: nonfinite or out-of-bounds scores")
    if constant is not None:
        actual = {name for name in scored if scores[name].max() - scores[name].min() <= 1e-12}
        if actual != constant:
            raise ValueError(f"{path}: constant columns differ from the audit")
    return scores


def validate_cohort(out, data, cohort, module_sizes, manifest):
    snapshot = cohort.snapshot
    folder = out / "cohorts" / snapshot
    processed = data / "processed" / snapshot
    source_samples = pd.read_csv(processed / "samples.csv", dtype=str, usecols=["sample_id"])
    source_features = pd.read_csv(processed / "genes.csv", dtype=str, usecols=["feature_id"])
    source_ids = list(source_samples.sample_id)
    if len(source_ids) != cohort.profiles or len(set(source_ids)) != len(source_ids):
        raise ValueError(f"{snapshot}: invalid sample inventory")
    audit = pd.read_csv(folder / "feature_mapping_audit.csv.gz", dtype=str, keep_default_na=False)
    if list(audit.feature_id) != list(source_features.feature_id) or len(audit) != cohort.source_features:
        raise ValueError(f"{snapshot}: audit does not account for all source features")
    background = audit.loc[audit.status.eq("selected"), "gene_id"]
    if not background.is_unique or len(background) != cohort.background_genes:
        raise ValueError(f"{snapshot}: invalid background size or gene identity")
    selected = set(background)
    expression_path = folder / "expression.csv.gz"
    if pd.read_csv(expression_path, nrows=0).columns.tolist() != ["gene_id", *source_ids]:
        raise ValueError(f"{snapshot}: derived expression sample order differs")
    probes = [0, len(source_ids) // 2, len(source_ids) - 1]
    names = [source_ids[i] for i in probes]
    derived = pd.read_csv(expression_path, usecols=["gene_id", *names], dtype={"gene_id": str})
    if not derived.gene_id.is_unique or set(derived.gene_id) != selected:
        raise ValueError(f"{snapshot}: expression background differs from selected genes")
    chosen = audit.loc[background.index].iloc[[0, len(background) // 2, len(background) - 1]]
    h5ad = data / "anndata" / snapshot / "expression.h5ad"
    with h5py.File(h5ad) as h5:
        expected = h5["X"][probes, :][:, chosen.index].T
    if snapshot == "moscow-v1":
        totals = manifest["cohorts"][snapshot]["expression_metadata"]["library_sizes"]
        expected = np.log2(1 + expected * 1e6 / [totals[name] for name in names])
    elif snapshot in LOG1P:
        expected = np.log2(1 + expected)
    actual = derived.set_index("gene_id").loc[chosen.gene_id, names].to_numpy()
    if not np.allclose(actual, expected, rtol=1e-12, atol=1e-12):
        raise ValueError(f"{snapshot}: derived expression spot-check differs from the source transform")
    before = pd.read_csv(folder / "coverage_before_scoring.csv", keep_default_na=False)
    if list(before.module) != list(module_sizes.index) or list(before.original_size) != list(module_sizes):
        raise ValueError(f"{snapshot}: coverage audit labels or module sizes differ")
    sets = pd.read_csv(folder / "eligible_sets.tsv", sep="\t", dtype=str)
    eligible = {}
    for row in before.itertuples():
        mapped = set(row.mapped_gene_ids.split("|")) if row.mapped_gene_ids else set()
        measured = set(row.scoring_gene_ids.split("|")) if row.scoring_gene_ids else set()
        if (len(mapped) != row.mapped_genes or measured != mapped & selected or
                len(measured) != row.measured_variable_genes or
                not np.isclose(row.coverage_fraction, len(measured) / row.original_size)):
            raise ValueError(f"{snapshot} {row.module}: inconsistent coverage counts")
        passes = (len(measured) >= manifest["min_genes"] and
                  row.coverage_fraction >= manifest["min_fraction"] and len(measured) < len(selected))
        if passes != (row.status == "eligible"):
            raise ValueError(f"{snapshot} {row.module}: incorrect eligibility")
        if passes:
            eligible[row.module] = measured
    if sets.duplicated().any() or sets.groupby("module").gene_id.agg(set).to_dict() != eligible:
        raise ValueError(f"{snapshot}: scoring input sets differ from the audited sets")
    return source_ids, set(eligible)


def make_report(summary, coverage, technical, sensitivity, inventory, manifest):
    broad = coverage.loc[coverage.broad_followup_candidate]
    frequencies = broad.groupby("module").size()
    n_broad = summary.loc[~summary.restricted_background, "snapshot"].nunique()
    scored = int(summary.scored_modules.sum())
    nonempty = int(summary.scored_modules.gt(0).sum())
    profiles = int(summary.loc[summary.scored_modules.gt(0), "profiles"].sum())
    lines = [
        "# CampLab GSVA scoring and QC", "",
        f"Audited **{len(summary)} cohorts, {summary.profiles.sum():,} profiles and {len(coverage):,} cohort–module pairs**.",
        f"Scored **{scored:,} cohort–module pairs** across **{nonempty} cohorts ({profiles:,} profiles)**.",
        f"The other {len(coverage) - scored:,} pairs are NA. Profiles may repeat across studies.", "",
        f"Engine **{manifest['engine']} {manifest['versions'].get('gseapy', '2.6.15')}**, within cohort with a Gaussian CDF, "
        "weight 1 and signed modified Kuiper scoring. Bioconductor could not be installed from this shell. "
        "Its optional runner was not exercised and numerical agreement between engines remains unverified.", "",
        "## Coverage and quality checks", "",
        "Modules needed at least five measured variable genes and at least 50% of their original membership. "
        "Twenty-eight modules contain fewer than five genes in the workbook and are ineligible in every cohort. "
        "The measured background includes genes outside the 166 modules.", "",
        "| Snapshot | Profiles | Variable background genes | Modules scored | Modules unscored |",
        "|---|---:|---:|---:|---:|",
    ]
    for row in summary.itertuples():
        lines.append(f"| {row.snapshot} | {row.profiles} | {row.background_genes:,} | {row.scored_modules} | {row.unscored_modules} |")
    lines.extend([
        "",
        f"Read-back checks confirmed score dimensions, exact sample and module order, finite values for scored pairs, "
        f"and all-NA columns for ineligible pairs. **{summary.scored_constant_modules.sum()}** scored pairs had constant scores. "
        f"Input memberships and score eligibility were cross-checked against the feature audits.", "",
        f"Across the {n_broad} cohorts without a flagged restricted assay background, "
        f"**{frequencies.eq(n_broad).sum()} modules** had nonconstant scores in every cohort. "
        "This is a coverage screen for follow-up. Any pooled or cross-study assessment still needs compatible endpoints, "
        "independent specimens, and cohort-specific interpretation. Absolute GSVA scores depend on cohort composition and platform.", "",
        "Klein is primarily chromosome 1, and Nakagawa uses targeted DASL panels. "
        "Their measured backgrounds preclude broad cross-cohort comparison. "
        "Den, Erho and Karnes represent exon-level probe signals and do not provide direct gene-level abundance measurements. "
        "DKFZ is the public 95-donor subset. CPGEA is a secondary derivative and retains the unresolved FOXA1 labels. "
        "CIT excludes OCT_069 and OCT_056 upstream. L60 retains the unresolved source annotation “Neuroendocrine.”", "",
        "## Technical and Taylor sensitivity checks", "",
    ])
    for label, group in sensitivity.groupby("comparison", sort=False):
        rho = group.spearman_rho.dropna()
        lines.append(f"- Taylor `{label}` had a median within-module Spearman correlation of **{rho.median():.3f}** "
                     f"against the primary scores (minimum {rho.min():.3f}, "
                     f"{int(rho.lt(.8).sum())} of {len(rho)} below 0.80).")
    available = technical.loc[technical.value.notna()].copy()
    available["strength"] = available.value.abs()
    for field in ["median_analysis_intensity", "full_library_size"]:
        subset = available.loc[available.technical_variable.eq(field)]
        if not subset.empty:
            top = subset.loc[subset.strength.idxmax()]
            lines.append(f"- The largest absolute {field.replace('_', ' ')} association was "
                         f"ρ = {top.value:.3f} for {top.module} in {top.snapshot}.")
    batch = available.loc[available.statistic.eq("batch_eta_squared")]
    if not batch.empty:
        top = batch.loc[batch.strength.idxmax()]
        lines.append(f"- The largest available batch/centre association was η² = {top.value:.3f} "
                     f"for {top.module} in {top.snapshot} ({top.technical_variable}).")
    lines.extend([
        "",
        "These descriptive checks cannot distinguish technical artifacts from biological or sampling differences. "
        "Batch QC was limited to available recorded batch/centre columns.", "",
        "## Outcome-association review", "",
        "The previous local CampLab pilot compared expression scores and contains no patient-outcome models. "
        "The historical repo outcome report uses PCA scores for five Hallmark sets. In those exploratory models, "
        "E2F and G2M each had HR 1.75 per score SD for TCGA PFI and about 1.60 for Stockholm BCR. "
        "Taylor DFS estimates were in the opposite direction with intervals spanning 1. "
        "Those estimates belong to the historical Hallmark analysis. The newly scored CampLab modules have no outcome estimates in this release. "
        "The historical Sboner results require review under its outcome-selected sampling design.", "",
        "The inventory records the following endpoint counts as **eligible profiles/events** for prioritized review. "
        "Event counts are provided for planning, with cohort design, covariates and the intended analysis still to be reviewed.", "",
        "| Snapshot | Recorded endpoints |",
        "|---|---|",
    ])
    for item in inventory.itertuples():
        if item.snapshot in {"tcga-prad-v2", "stockholm-v1", "cambridge-v2", "belfast-v1",
                             "taylor-v2", "cit-fullsource-v1", "long-v1", "mortensen-v1"}:
            lines.append(f"| {item.snapshot} | {item.endpoints} |")
    lines.extend([
        "",
        "No new outcome models were fit. Scores are exploratory expression-enrichment measurements.", "",
        "## Outputs", "",
        "- `cohorts/<snapshot>/gsva_scores.csv`, `expression.csv.gz`, feature mapping and sample QC audits",
        "- `module_coverage.csv`, `module_support.csv`, `cohort_summary.csv`, `technical_associations.csv`, `taylor_sensitivity.csv`",
        "- `coverage_heatmap.png`, `score_distributions.png`, `technical_associations.png`, `taylor_sensitivity.png`",
        "- `manifest.json`, `validation.json`, `checksums.sha256`, `run.log`",
        "- Historical outcome source: `docs/module_scoring.md`",
        "",
        "From the repo root, rerun scoring into a fresh output directory and then validate it.", "",
        "```sh",
        "MPLCONFIGDIR=/tmp/dsbio-matplotlib .venv/bin/python -u scripts/gsva/run.py --engine gseapy --out data/analysis/camplab-gsva-replay-v3 > /tmp/dsbio-gsva-replay.log 2>&1",
        ".venv/bin/python scripts/gsva/validate.py --out data/analysis/camplab-gsva-replay-v3 --log /tmp/dsbio-gsva-replay.log",
        "```", "",
    ])
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--log", type=Path, required=True)
    parser.add_argument("--data", type=Path, default=Path("data/full-validation-all"))
    parser.add_argument("--repeat-from", type=Path, help="Optional earlier run of the same settings")
    parser.add_argument("--allow-readme-drift", action="store_true",
                        help="Record changes to scripts/gsva/README.md; scientific input hashes remain strict")
    args = parser.parse_args()
    out = args.out
    manifest = json.loads((out / "manifest.json").read_text())
    if manifest["status"] != "complete":
        raise ValueError("Analysis run is not marked complete")
    for line in (out / "checksums.sha256").read_text().splitlines():
        expected, name = line.split(maxsplit=1)
        if sha(out / name) != expected:
            raise ValueError(f"Output checksum mismatch for {name}")
    documentation_drift = []
    for name, expected in manifest["input_sha256"].items():
        actual = sha(Path(name))
        if actual != expected:
            if args.allow_readme_drift and Path(name).resolve() == Path('scripts/gsva/README.md').resolve():
                documentation_drift.append({"path": name, "expected_sha256": expected, "actual_sha256": actual})
                continue
            raise ValueError(f"Run input changed: {name}")
    summary = pd.read_csv(out / "cohort_summary.csv")
    coverage = pd.read_csv(out / "module_coverage.csv")
    technical = pd.read_csv(out / "technical_associations.csv")
    sensitivity = pd.read_csv(out / "taylor_sensitivity.csv")
    inventory = pd.read_csv("docs/results/cohort_inventory_2026-11-24.csv")
    module_sizes = pd.read_csv(out / "camplab_modules_info.csv").set_index("module").n_genes
    if (len(summary) != 20 or summary.profiles.sum() != 4073 or len(coverage) != 3320 or
            coverage[["snapshot", "module"]].duplicated().any()):
        raise ValueError("Cohort or cohort/module universe mismatch")
    repeats = {}
    for cohort in summary.itertuples():
        source_ids, eligible = validate_cohort(out, args.data, cohort, module_sizes, manifest)
        current = coverage.loc[coverage.snapshot.eq(cohort.snapshot)].set_index("module")
        scored = set(current.loc[current.status.isin(["scored", "scored_constant"])].index)
        constant = set(current.loc[current.status.eq("scored_constant")].index)
        if eligible != scored or len(current) != len(module_sizes) or len(scored) != cohort.scored_modules:
            raise ValueError(f"{cohort.snapshot}: final scoring status differs from eligibility")
        path = out / "cohorts" / cohort.snapshot / "gsva_scores.csv"
        scores = validate_scores(path, source_ids, list(module_sizes.index), scored, constant)
        if args.repeat_from:
            previous = args.repeat_from / "cohorts" / cohort.snapshot / "gsva_scores.csv"
            if previous.is_file():
                current_digest = sha(path)
                if sha(previous) != current_digest:
                    raise ValueError(f"{cohort.snapshot}: scores differ from the earlier run")
                repeats[cohort.snapshot] = current_digest
        if cohort.snapshot != "taylor-v2":
            continue
        for label, group in sensitivity.groupby("comparison"):
            alternate = validate_scores(out / "sensitivity/taylor-v2" / label / "gsva_scores.csv",
                                        source_ids, list(module_sizes.index), scored, None)
            if set(group.module) != scored:
                raise ValueError(f"{label}: missing Taylor sensitivity summaries")
            for row in group.itertuples():
                left, right = scores[row.module], alternate[row.module]
                if not np.isclose((left - right).abs().mean(), row.mean_abs_score_delta, atol=1e-12):
                    raise ValueError(f"{label} {row.module}: Taylor score delta mismatch")
    log_text = args.log.read_text()
    if "Completed 3,320 coverage rows and all cohort scoring checks" not in log_text:
        raise ValueError("Run log has no completion marker")
    supported = coverage.loc[coverage.broad_followup_candidate].groupby("module").snapshot.agg("|".join)
    support = module_sizes.rename("original_size").to_frame()
    support["cohorts_with_nonconstant_scores"] = coverage.loc[coverage.status.eq("scored")].groupby("module").size().reindex(module_sizes.index, fill_value=0)
    support["broad_background_cohorts"] = supported.reindex(module_sizes.index, fill_value="")
    support["broad_background_cohort_count"] = support.broad_background_cohorts.apply(lambda value: len(value.split("|")) if value else 0)
    support.to_csv(out / "module_support.csv")
    (out / "run.log").write_text(log_text)
    (out / "report.md").write_text(make_report(summary, coverage, technical, sensitivity, inventory, manifest))
    result = {
        "status": "passed", "cohorts": len(summary), "cohort_profiles": int(summary.profiles.sum()),
        "coverage_rows": len(coverage), "scored_cohort_module_pairs": int(summary.scored_modules.sum()),
        "byte_identical_score_repeats": repeats,
        "documentation_drift": documentation_drift,
        "validator_sha256": sha(Path(__file__)),
        "historical_outcome_report_sha256": sha(Path("docs/module_scoring.md")),
    }
    (out / "validation.json").write_text(json.dumps(result, indent=2) + "\n")
    paths = sorted(path for path in out.rglob("*") if path.is_file() and path.name != "checksums.sha256")
    checksum_text = "".join(f"{sha(path)}  {path.relative_to(out)}\n" for path in paths)
    (out / "checksums.sha256").write_text(checksum_text)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
