"""Prepare verified cohort exports and run within-cohort CampLab GSVA."""
import argparse
import hashlib
import json
import platform
import shutil
import subprocess
import sys
from importlib.metadata import version
from pathlib import Path

import h5py
import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

MIN_GENES = 5
MIN_FRACTION = 0.50
LOG1P = {"cpgea-public-v1", "dkfz-eopc-public-recovery-v1", "long-v1", "sun-v1"}
PSR = {"den-v1", "erho-v1", "karnes-v1", "klein-v1"}
RESTRICTED = {"klein-v1", "nakagawa-v1"}
RNA = {"moscow-v1", "cpgea-public-v1", "dkfz-eopc-public-recovery-v1",
       "long-v1", "tcga-prad-v2"}
DEPOSITED = {"belfast-v1", "cambridge-v2", "cancermap-v1", "cit-fullsource-v1",
             "cpc-gene-v1", "mortensen-v1", "nakagawa-v1", "sboner-v2",
             "stockholm-v1", "taylor-v2", "tcga-prad-v2"} | PSR
BATCH = {"cancermap-v1": "geo__centre", "cpc-gene-v1": "geo__batch",
         "sboner-v2": "batch"}
LIMITS = {
    "cpgea-public-v1": "Secondary derivative; ten disputed FOXA1 labels preserved",
    "dkfz-eopc-public-recovery-v1": "Public 95-donor subset; one of 118 regions retained per donor",
    "cit-fullsource-v1": "OCT_069 and OCT_056 excluded upstream; 139 arrays normalized, 99 tumors exported",
    "klein-v1": "Primarily chromosome 1; restricted measured background",
    "nakagawa-v1": "Targeted DASL panels; restricted measured background and nested case-control sample",
    "sboner-v2": "Outcome-selected strata; selection and batch may be confounded",
    "taylor-v2": "Exact deposited scale unresolved; two sensitivity runs",
    "erho-v1": "Exon-level proxy; Mayo/Decipher patient overlap unresolved",
    "karnes-v1": "Exon-level proxy; Mayo/Decipher patient overlap unresolved",
    "den-v1": "Exon-level proxy; postoperative radiotherapy cohort",
}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def write_json(path, content):
    path.write_text(json.dumps(content, indent=2, sort_keys=True) + "\n")


def checked_hashes(directory):
    manifest = directory / "checksums.sha256"
    result = {manifest.name: sha(manifest)}
    for line in manifest.read_text().splitlines():
        expected, name = line.split(maxsplit=1)
        if sha(directory / name) != expected:
            raise ValueError(f"Checksum mismatch for {directory / name}")
        result[name] = expected
    return result


def strings(node):
    if isinstance(node, h5py.Group):
        if "categories" in node:
            categories = strings(node["categories"])
            return [categories[i] if i >= 0 else "" for i in node["codes"][:]]
        values = node["values"].asstr()[:]
        return np.where(node["mask"][:], "", values).tolist()
    if node.dtype.kind in "OSU":
        return node.asstr()[:].tolist()
    return node[:].astype(str).tolist()


def load_cohort(root, entry):
    cohort = entry.snapshot
    processed = root / "processed" / cohort
    anndata = root / "anndata" / cohort
    hashes = {"processed": checked_hashes(processed), "anndata": checked_hashes(anndata)}
    annotations = pd.read_csv(processed / "genes.csv", dtype=str, keep_default_na=False)
    ids = pd.read_csv(processed / "samples.csv", dtype=str, keep_default_na=False)["sample_id"]
    clinical = pd.read_csv(processed / "clinical.csv", dtype=str, keep_default_na=False)
    if "sample_id" not in clinical or not set(clinical.sample_id).issubset(ids):
        raise ValueError(f"{cohort}: clinical index is incompatible with the expression profiles")
    csv_columns = pd.read_csv(processed / "expression.csv.gz", nrows=0).columns.tolist()
    with h5py.File(anndata / "expression.h5ad") as h5:
        if list(ids) != strings(h5["obs/sample_id"]) or list(annotations.feature_id) != strings(h5["var/feature_id"]):
            raise ValueError(f"{cohort}: processed and AnnData indices differ")
        if csv_columns != ["feature_id", *ids] or not ids.is_unique or not annotations.feature_id.is_unique:
            raise ValueError(f"{cohort}: expression labels are not unique and aligned")
        if h5["X"].shape != (entry.profiles, entry.features):
            raise ValueError(f"{cohort}: inventory and expression shapes differ")
        matrix = h5["X"][:]
        batch_key = BATCH.get(cohort)
        batch = strings(h5["obs"][batch_key]) if batch_key else None
    metadata = json.loads((processed / "metadata.json").read_text())
    return annotations, ids, matrix, batch, metadata, hashes


def transform(cohort, matrix, ids, metadata):
    if cohort == "moscow-v1":
        source_totals = metadata["expression"]["library_sizes"]
        if set(source_totals) != set(ids) or not np.isfinite(matrix).all() or (matrix < 0).any():
            raise ValueError("Moscow counts or library IDs are invalid")
        if not np.equal(matrix, np.floor(matrix)).all():
            raise ValueError("Moscow counts are not integers")
        totals = np.array([source_totals[sample] for sample in ids])
        if not np.isfinite(totals).all() or (totals <= 0).any() or (matrix.sum(axis=1) > totals).any():
            raise ValueError("Moscow full-source library totals are invalid")
        return np.log2(1 + matrix * (1e6 / totals[:, None])), "log2(1 + CPM)", totals
    if cohort in LOG1P:
        if (matrix[np.isfinite(matrix)] < 0).any():
            raise ValueError(f"{cohort}: expected nonnegative deposited expression")
        return np.log2(1 + matrix), "log2(1 + deposited signal)", None
    if cohort not in DEPOSITED:
        raise ValueError(f"No approved preprocessing for {cohort}")
    return matrix, "deposited normalized scale", None


def select_features(annotations, matrix, cohort, alternative=False):
    genes = annotations.copy()
    genes["status"] = "candidate"
    identifier_pattern = r"ENSG[0-9]+" if cohort == "belfast-v1" else r"[1-9][0-9]*"
    valid = genes.gene_id.str.fullmatch(identifier_pattern) & genes.gene_symbol.ne("")
    genes.loc[~valid, "status"] = "invalid_gene_identity"
    pairs = genes.loc[valid, ["gene_symbol", "gene_id"]].drop_duplicates()
    ambiguous_symbols = pairs.loc[pairs.gene_symbol.duplicated(keep=False), "gene_symbol"]
    ambiguous_ids = pairs.loc[pairs.gene_id.duplicated(keep=False), "gene_id"]
    ambiguous = genes.gene_symbol.isin(ambiguous_symbols) | genes.gene_id.isin(ambiguous_ids)
    genes.loc[valid & ambiguous, "status"] = "ambiguous_symbol_gene_id"
    mapped = genes.loc[genes.status.eq("candidate"), ["gene_symbol", "gene_id"]].drop_duplicates()
    if cohort in RNA or cohort == "cpc-gene-v1":
        candidates = genes.loc[genes.status.eq("candidate")]
        duplicate = candidates.gene_id.duplicated(keep=False)
        genes.loc[candidates.index[duplicate], "status"] = "duplicate_gene_level_rows"
    if cohort in PSR:
        candidates = genes.loc[genes.status.eq("candidate")]
        multiple = candidates.groupby("gene_id").source_transcript_cluster_id.nunique().gt(1)
        different = candidates.gene_id.isin(multiple[multiple].index)
        missing = candidates.source_transcript_cluster_id.eq("")
        genes.loc[candidates.index[different | missing], "status"] = "ambiguous_or_missing_transcript_cluster"
    finite = np.isfinite(matrix).all(axis=0)
    variable = np.ptp(matrix, axis=0) > 1e-12
    genes["finite_expression"] = finite
    genes["variable_expression"] = finite & variable
    mask = genes.status.eq("candidate")
    genes.loc[mask & ~finite, "status"] = "nonfinite_feature"
    genes.loc[mask & finite & ~variable, "status"] = "constant_feature"
    candidates = genes.loc[genes.status.eq("candidate")].copy()
    metric = np.empty(len(candidates))
    for start in range(0, len(candidates), 2048):
        end = start + 2048
        chunk = matrix[:, candidates.index[start:end]]
        if alternative:
            quartiles = np.quantile(chunk, [0.25, 0.75], axis=0)
            metric[start:end] = quartiles[1] - quartiles[0]
        else:
            metric[start:end] = np.median(chunk, axis=0)
    genes["selection_statistic"] = np.nan
    genes.loc[candidates.index, "selection_statistic"] = metric
    candidates["selection_statistic"] = metric
    keys = ["selection_statistic", "feature_id"]
    order = [False, True]
    if cohort == "nakagawa-v1":
        keys = ["source_platform", *keys]
        order = [True, *order]
    selected = candidates.sort_values(keys, ascending=order).drop_duplicates("gene_id").sort_values("gene_id")
    genes.loc[candidates.index, "status"] = "nonrepresentative_feature"
    genes.loc[selected.index, "status"] = "selected"
    return selected, mapped, genes


def coverage(members, mapped, selected, cohort):
    mapping = mapped.set_index("gene_symbol").gene_id.to_dict()
    measured = set(selected.gene_id)
    audit, sets = [], {}
    for module, symbols in members.items():
        mapped_ids = [mapping[symbol] for symbol in symbols if symbol in mapping]
        variable_ids = [identifier for identifier in mapped_ids if identifier in measured]
        fraction = len(variable_ids) / len(symbols)
        reasons = []
        if len(symbols) < MIN_GENES:
            reasons.append("structurally_undersized")
        else:
            if len(variable_ids) < MIN_GENES:
                reasons.append("below_minimum_variable_genes")
            if fraction < MIN_FRACTION:
                reasons.append("below_minimum_coverage")
            if len(variable_ids) == len(measured):
                reasons.append("no_complement_background")
        if not reasons:
            sets[module] = variable_ids
        audit.append({
            "snapshot": cohort, "module": module, "original_size": len(symbols),
            "mapped_genes": len(mapped_ids), "measured_variable_genes": len(variable_ids),
            "coverage_fraction": fraction, "mapped_gene_ids": "|".join(mapped_ids),
            "scoring_gene_ids": "|".join(variable_ids),
            "status": "ineligible" if reasons else "eligible",
            "exclusion_reasons": "|".join(reasons), "restricted_background": cohort in RESTRICTED,
        })
    return pd.DataFrame(audit), sets


def score(frame, sets, engine, rscript, folder):
    if not sets:
        return pd.DataFrame(index=frame.columns)
    if engine == "gseapy":
        import gseapy
        result = gseapy.gsva(data=frame.reset_index(), gene_sets=sets, kcdf="Gaussian", weight=1,
                             mx_diff=True, abs_rnk=False, min_size=MIN_GENES,
                             max_size=max(map(len, sets.values())), threads=2,
                             seed=123, outdir=None, verbose=False)
        if set(result.gmt) != set(sets) or any(set(result.gmt[k]) != set(v) for k, v in sets.items()):
            raise ValueError("GSEApy changed the audited gene sets")
        if not result.data.index.equals(frame.index) or not result.data.columns.equals(frame.columns):
            raise ValueError("GSEApy changed the measured expression background")
        scores = result.res2d.pivot(index="Name", columns="Term", values="ES").astype(float)
    else:
        source = Path(__file__).with_name("score.R")
        with (folder / "engine.log").open("w") as log:
            subprocess.run([rscript, str(source), str(folder / "expression.csv.gz"),
                            str(folder / "eligible_sets.tsv"), str(folder / "engine_scores.csv")],
                           stdout=log, stderr=subprocess.STDOUT, check=True)
        scores = pd.read_csv(folder / "engine_scores.csv", index_col=0, dtype={0: str})
    if not scores.index.is_unique or not scores.columns.is_unique:
        raise ValueError("GSVA returned duplicate samples or modules")
    if set(scores.index) != set(frame.columns) or set(scores.columns) != set(sets):
        raise ValueError("GSVA results do not match the eligible sets and expected samples")
    if not np.isfinite(scores.to_numpy()).all() or (scores.abs() > 1 + 1e-10).any().any():
        raise ValueError("GSVA results contain nonfinite or out-of-bounds values")
    return scores.reindex(index=frame.columns, columns=list(sets))


def write_inputs(folder, frame, sets):
    folder.mkdir(parents=True)
    frame.to_csv(folder / "expression.csv.gz", index_label="gene_id",
                 compression={"method": "gzip", "mtime": 0, "compresslevel": 3})
    pd.DataFrame([(module, gene) for module, genes in sets.items() for gene in genes],
                 columns=["module", "gene_id"]).to_csv(folder / "eligible_sets.tsv", sep="\t", index=False)


def associations(scores, technical, batch_key):
    rows = []
    for module in scores:
        values = scores[module]
        for metric in ["median_source_intensity", "median_analysis_intensity", "full_library_size"]:
            if metric not in technical:
                continue
            feature = technical[metric]
            result = values.corr(feature, method="spearman") if values.nunique() > 1 and feature.nunique() > 1 else np.nan
            rows.append((module, metric, "spearman_rho", result, len(values), np.nan))
        if batch_key:
            groups = technical[batch_key]
            count = groups.map(groups.value_counts())
            use = groups.ne("") & count.ge(3)
            subgroups, subset = groups[use], values[use]
            groups_n = subgroups.nunique()
            total = ((subset - subset.mean()) ** 2).sum()
            result = ((subset.groupby(subgroups).transform("mean") - subset.mean()) ** 2).sum() / total if groups_n >= 2 and total > 0 else np.nan
            rows.append((module, batch_key, "batch_eta_squared", result, len(subset), groups_n))
    return pd.DataFrame(rows, columns=["module", "technical_variable", "statistic", "value",
                                      "profiles_used", "batch_groups_used"])


def qc_figures(out, all_coverage, distributions, technical, sensitivity):
    matrix = all_coverage.pivot(index="snapshot", columns="module", values="coverage_fraction")
    matrix = matrix.reindex(columns=sorted(matrix, key=lambda item: int(item[1:])))
    fig, ax = plt.subplots(figsize=(15, 6), layout="constrained")
    view = ax.imshow(matrix, vmin=0, vmax=1, cmap="viridis", aspect="auto")
    ax.set_yticks(range(len(matrix)), matrix.index, fontsize=8)
    ticks = list(range(0, len(matrix.columns), 10))
    ax.set_xticks(ticks, matrix.columns[ticks])
    ax.set_xlabel("CampLab module")
    fig.colorbar(view, ax=ax, label="Variable measured genes / original module size")
    fig.savefig(out / "coverage_heatmap.png", dpi=170)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(10, 7), layout="constrained")
    labels = list(distributions)
    if labels:
        ax.boxplot([distributions[key] for key in labels], orientation="horizontal",
                   tick_labels=labels, showfliers=False)
    ax.set_xlabel("GSVA score within each cohort (all scored sample–module pairs)")
    fig.savefig(out / "score_distributions.png", dpi=170)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(14, 7), layout="constrained", sharey=True)
    for ax, statistic in zip(axes, ["spearman_rho", "batch_eta_squared"]):
        sub = technical.loc[technical.statistic.eq(statistic)]
        for i, label in enumerate(labels):
            group = sub.loc[sub.snapshot.eq(label)]
            for key, values in group.groupby("technical_variable"):
                ax.scatter(values.value, np.full(len(values), i), s=8, alpha=.30, label=key)
        ax.set_yticks(range(len(labels)), labels, fontsize=8)
        ax.set_xlabel(statistic.replace("_", " "))
        handles, names = ax.get_legend_handles_labels()
        legend = dict(zip(names, handles))
        if legend:
            ax.legend(legend.values(), legend.keys(), fontsize=7, loc="best")
    fig.savefig(out / "technical_associations.png", dpi=170)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8, 4), layout="constrained")
    for name, group in sensitivity.groupby("comparison"):
        ax.hist(group.spearman_rho.dropna(), bins=np.linspace(-1, 1, 41), histtype="step", label=name)
    ax.set(xlabel="Within-module Spearman correlation across Taylor samples", ylabel="Modules")
    if len(sensitivity):
        ax.legend()
    fig.savefig(out / "taylor_sensitivity.png", dpi=170)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("data/full-validation-all"))
    parser.add_argument("--inventory", type=Path, default=Path("docs/results/cohort_inventory_2026-11-24.csv"))
    parser.add_argument("--recorded-checks", type=Path, default=Path("docs/provenance/real_source_checks_2026-11-24.json"))
    parser.add_argument("--modules", type=Path, default=Path("data/analysis/preserved-pca-gsva-source/modules"))
    parser.add_argument("--workbook", type=Path, default=Path("data/raw/modules/Supp_Table_2_Module_List.xlsx"))
    parser.add_argument("--pilot", type=Path, default=Path("data/analysis/camplab-pca-gsva-v1/analysis_manifest.json"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--engine", choices=["gseapy", "bioconductor"], default="bioconductor")
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    if args.engine == "gseapy" and version("gseapy") != "1.3.0":
        raise ValueError("This run requires GSEApy 1.3.0")
    if args.engine == "bioconductor":
        subprocess.run([args.rscript, "--vanilla", "-e",
                        'stopifnot(getRversion() >= "4.6", getRversion() < "4.7", packageVersion("GSVA") == "2.6.15")'],
                       check=True)
    files = {name: args.modules / f"camplab_modules{name}.csv" for name in ["", "_info"]}
    source = args.modules / "camplab_modules_source.json"
    pilot = json.loads(args.pilot.read_text())
    if sha(files[""]) != pilot["modules_sha256"] or sha(files["_info"]) != pilot["module_info_sha256"]:
        raise ValueError("CampLab definitions do not match the pilot")
    if sha(args.workbook) != json.loads(source.read_text())["source_sha256"]:
        raise ValueError("CampLab workbook checksum does not match the source record")
    annotations = pd.read_csv(files["_info"], keep_default_na=False)
    membership = pd.read_csv(files[""], dtype=str, keep_default_na=False)
    groups = membership.groupby("module", sort=False).gene.agg(list).to_dict()
    members = {module: groups[module] for module in annotations.module}
    if len(members) != len(annotations) or len(members) != len(groups) or len(members) != 166:
        raise ValueError("Expected 166 matching, unique CampLab module definitions")
    if membership.duplicated().any() or membership.gene.eq("").any() or any(
        len(members[row.module]) != row.n_genes for row in annotations.itertuples()
    ):
        raise ValueError("CampLab gene membership is inconsistent")
    inventory = pd.read_csv(args.inventory)
    recorded = {row["dataset"]: row for row in json.loads(args.recorded_checks.read_text())["checks"]}
    if len(inventory) != 20 or inventory.profiles.sum() != 4073 or set(inventory.snapshot) != set(recorded):
        raise ValueError("Expected 20 recorded cohorts and 4,073 profiles")
    out = args.out
    out.mkdir(parents=True)
    for path in [*files.values(), source]:
        shutil.copyfile(path, out / path.name)
    validation = Path("docs/full_source_validation.md")
    provenance = [*files.values(), source, args.workbook, args.pilot, args.inventory,
                  args.recorded_checks, validation, Path(__file__), Path(__file__).with_name("score.R"),
                  Path(__file__).with_name("README.md")]
    versions = {key: version(key) for key in ["pandas", "numpy", "h5py", "matplotlib", "scipy"]}
    if args.engine == "gseapy":
        versions["gseapy"] = version("gseapy")
    full_manifest = {
        "status": "started", "engine": args.engine, "versions": versions,
        "platform": platform.platform(), "python": sys.version,
        "repo_head": subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
        "branch": subprocess.check_output(["git", "branch", "--show-current"], text=True).strip(),
        "command": sys.argv, "module_count": len(members), "min_genes": MIN_GENES,
        "min_fraction": MIN_FRACTION, "variable_range_floor": 1e-12,
        "settings": {"kcdf": "Gaussian", "tau": 1, "maxDiff": True, "absRanking": False,
                     "gseapy_threads": 2, "seed": 123, "max_size": "largest eligible set for GSEApy; Inf in R"},
        "pilot_settings": pilot["gsva"], "input_sha256": {str(path): sha(path) for path in provenance},
        "cohorts": {},
    }
    write_json(out / "manifest.json", full_manifest)

    all_coverage, summaries, technical_all, distributions, sensitivity_results = [], [], [], {}, []
    for entry in inventory.itertuples():
        cohort = entry.snapshot
        ref = recorded[cohort]
        if ref["errors"] or (entry.profiles, entry.features) != (ref["samples"], ref["feature_rows"]):
            raise ValueError(f"{cohort}: recorded checks disagree with the inventory")
        print(f"Preparing {cohort}", flush=True)
        source_genes, ids, raw, batch, metadata, hashes = load_cohort(args.data, entry)
        matrix, transformation, totals = transform(cohort, raw, ids, metadata)
        selected, mapped, audit = select_features(source_genes, matrix, cohort)
        if selected.empty:
            raise ValueError(f"{cohort}: no usable background genes")
        frame = pd.DataFrame(matrix[:, selected.index].T, index=pd.Index(selected.gene_id),
                             columns=pd.Index(ids, name="sample_id"))
        cover, sets = coverage(members, mapped, selected, cohort)
        folder = out / "cohorts" / cohort
        write_inputs(folder, frame, sets)
        cover.to_csv(folder / "coverage_before_scoring.csv", index=False)
        audit.to_csv(folder / "feature_mapping_audit.csv.gz", index=False,
                     compression={"method": "gzip", "mtime": 0, "compresslevel": 3})
        technical = pd.DataFrame({"median_source_intensity": np.median(raw[:, selected.index], axis=1),
                                  "median_analysis_intensity": frame.median(axis=0)}, index=frame.columns)
        if totals is not None:
            technical["full_library_size"] = totals
        if batch is not None:
            technical[BATCH[cohort]] = batch
        technical.to_csv(folder / "sample_technical_qc.csv")
        cohort_manifest = {"profiles": len(ids), "features": len(source_genes),
                           "input_hashes": hashes, "expression_metadata": metadata["expression"],
                           "declared_scale": entry.scale, "analysis_transform": transformation,
                           "variable_background_genes": len(frame), "technical_batch_field": BATCH.get(cohort),
                           "feature_status_counts": audit.status.value_counts().to_dict(),
                           "restricted_background": cohort in RESTRICTED,
                           "limitation": LIMITS.get(cohort, "")}
        write_json(folder / "preprocessing.json", cohort_manifest)
        if cohort != "taylor-v2":
            del raw, matrix
        print(f"Scoring {cohort}: {len(sets)} modules across {len(frame)} background genes", flush=True)
        scores = score(frame, sets, args.engine, args.rscript, folder)
        constant = scores.columns[scores.max().sub(scores.min()).le(1e-12)]
        cover.loc[cover.module.isin(sets), "status"] = "scored"
        cover.loc[cover.module.isin(constant), "status"] = "scored_constant"
        scores_all = scores.reindex(columns=members)
        if list(scores_all.index) != list(ids) or list(scores_all.columns) != list(members):
            raise ValueError(f"{cohort}: final score axes differ from source indices")
        if set(scores_all.columns[scores_all.notna().all()]) != set(sets) or scores_all.drop(columns=list(sets)).notna().any().any():
            raise ValueError(f"{cohort}: score missingness disagrees with coverage")
        scores_all.to_csv(folder / "gsva_scores.csv", index_label="sample_id")
        cover = cover.merge(annotations[["module", "category", "annotation"]], on="module", validate="one_to_one")
        all_coverage.append(cover)
        diagnostics = associations(scores, technical, BATCH.get(cohort))
        diagnostics.insert(0, "snapshot", cohort)
        technical_all.append(diagnostics)
        if len(sets):
            distributions[cohort] = scores.to_numpy().ravel()
        reasons = cover.exclusion_reasons.loc[cover.exclusion_reasons.ne("")].str.split("|", regex=False).explode()
        summaries.append({
            "snapshot": cohort, "profiles": len(ids), "source_features": len(source_genes),
            "mapped_gene_identities": len(mapped), "background_genes": len(frame), "scored_modules": len(sets),
            "scored_constant_modules": len(constant), "unscored_modules": len(members) - len(sets),
            "structurally_undersized": int(reasons.eq("structurally_undersized").sum()),
            "below_minimum_variable_genes": int(reasons.eq("below_minimum_variable_genes").sum()),
            "below_minimum_coverage": int(reasons.eq("below_minimum_coverage").sum()),
            "no_complement_background": int(reasons.eq("no_complement_background").sum()),
            "restricted_background": cohort in RESTRICTED, "analysis_transform": transformation,
            "limitation": LIMITS.get(cohort, ""),
        })
        full_manifest["cohorts"][cohort] = cohort_manifest
        write_json(out / "manifest.json", full_manifest)
        if cohort != "taylor-v2":
            continue
        if (frame.to_numpy() < 0).any():
            raise ValueError("Taylor log-scale sensitivity expected nonnegative values")
        alternate, alt_mapped, alt_audit = select_features(source_genes, matrix, cohort, alternative=True)
        alt_frame = pd.DataFrame(matrix[:, alternate.index].T, index=pd.Index(alternate.gene_id),
                                 columns=frame.columns)
        alt_cover, alt_sets = coverage(members, alt_mapped, alternate, cohort)
        if sets != alt_sets or not frame.index.equals(alt_frame.index):
            raise ValueError("Taylor probe sensitivity changed the measured gene background")
        for label, alternate_frame in [("log2p1_same_features", np.log2(1 + frame)),
                                       ("largest_iqr_feature", alt_frame)]:
            alt_folder = out / "sensitivity" / cohort / label
            write_inputs(alt_folder, alternate_frame, sets)
            (alt_audit if label == "largest_iqr_feature" else audit).to_csv(
                alt_folder / "feature_mapping_audit.csv.gz", index=False,
                compression={"method": "gzip", "mtime": 0, "compresslevel": 3}
            )
            (alt_cover if label == "largest_iqr_feature" else cover).to_csv(
                alt_folder / "coverage.csv", index=False
            )
            alt_scores = score(alternate_frame, sets, args.engine, args.rscript, alt_folder)
            alt_scores.reindex(columns=members).to_csv(alt_folder / "gsva_scores.csv", index_label="sample_id")
            for module in sets:
                left, right = scores[module], alt_scores[module]
                rho = left.corr(right, method="spearman") if left.nunique() > 1 and right.nunique() > 1 else np.nan
                sensitivity_results.append((label, module, rho, (left - right).abs().mean()))
        print(f"Taylor probes changed under IQR selection: {(selected.feature_id.to_numpy() != alternate.feature_id.to_numpy()).sum()}", flush=True)

    coverage_table = pd.concat(all_coverage, ignore_index=True)
    if len(coverage_table) != 3320 or coverage_table[["snapshot", "module"]].duplicated().any():
        raise ValueError("Expected exactly 3,320 unique cohort/module coverage rows")
    coverage_table["broad_followup_candidate"] = coverage_table.status.eq("scored") & ~coverage_table.restricted_background
    coverage_table.to_csv(out / "module_coverage.csv", index=False)
    pd.DataFrame(summaries).to_csv(out / "cohort_summary.csv", index=False)
    technical_table = pd.concat(technical_all, ignore_index=True)
    technical_table.to_csv(out / "technical_associations.csv", index=False)
    sensitivity = pd.DataFrame(sensitivity_results, columns=["comparison", "module", "spearman_rho", "mean_abs_score_delta"])
    sensitivity.to_csv(out / "taylor_sensitivity.csv", index=False)
    qc_figures(out, coverage_table, distributions, technical_table, sensitivity)
    full_manifest["status"] = "complete"
    write_json(out / "manifest.json", full_manifest)
    with (out / "checksums.sha256").open("w") as output:
        for path in sorted(out.rglob("*")):
            if path.is_file() and path != out / "checksums.sha256":
                output.write(f"{sha(path)}  {path.relative_to(out)}\n")
    print("Completed 3,320 coverage rows and all cohort scoring checks", flush=True)


if __name__ == "__main__":
    main()
