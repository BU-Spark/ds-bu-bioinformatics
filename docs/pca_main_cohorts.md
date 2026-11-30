# PCA module scores: main analysis set (8 cohorts)

This document covers two steps, both run on the same 8 cohorts:

1. **PCA module scoring:** one score per patient for each CampLab module.
2. **Unadjusted Cox models:** whether each module score is associated with the cohort's outcome.

It also explains why these 8 cohorts were chosen as the main set and why the other cohorts
were left out.

## 1. Summary

| Item | Value |
|---|---|
| Modules | 166 CampLab single-cell atlas modules (L1–L166), 12,680 genes in total |
| Main analysis set | 8 cohorts, 1,486 patients |
| Cohorts built but not in the main set | 10 (plus 4 not built) |
| PCA module scores | Done for all 8 cohorts |
| Unadjusted Cox models | Done for all 8 cohorts |
| Modules scorable in at least one main cohort | 138 of 166 (28 modules have fewer than 5 genes) |
| Modules scorable in all 8 main cohorts | 114 |
| Scoring method | PC1 of z-scored module genes, signed toward higher expression, SD 1 within each cohort |
| Modules associated with outcome (pooled across 8 cohorts, FDR q < 0.05) | 25 of 138 |

**In short:** module scores are strongly and consistently associated with outcome across the
8 cohorts. Cell-division modules (L12, L11) go with higher risk; AR/luminal modules (L60, L16,
L58) go with lower risk.

## 2. Background

The project asks whether gene modules found in CampLab's prostate single-cell atlas predict
clinical outcome when measured in bulk tumor expression data. A module is a list of genes that
vary together across cells (for example, cell division, AR signaling, or extracellular matrix).

To test a module against outcome, each patient needs **one number per module**: a module score.
We compute it with PCA. Patrick built the original scoring engine (`module_scores.py`). The
scores-only runner (`pca_all_cohorts.py`) uses the same functions, so it gives identical scores.
It also writes scores for cohorts that have no outcome data, where `module_scores.py` stops
because it needs an outcome to fit a Cox model.

## 3. How cohorts were selected

The project question is predictive, so a cohort is in the main set only if it can test prediction.
It must meet all three criteria:

| # | Criterion | Why it matters |
|---|---|---|
| 1 | **Outcome status** is available for patients (event yes/no) | Without outcomes there is nothing to predict |
| 2 | **Follow-up time** is available (months to event or censoring) | Survival models (Cox, C-index) need time, not only yes/no |
| 3 | **Enough genes** on the platform to score most modules | A platform with a few hundred genes can score only a small part of the 166 modules |

The 8 cohorts below meet all three. They are also the 8 cohorts Patrick used for the Cox models
and forest plots, so the whole team works from one main set.

## 4. Main analysis set

### 4.1 Cohorts and data sources

| Cohort | Accession | Platform | Technology | Patients |
|---|---|---|---|---:|
| TCGA-PRAD | cBioPortal `prad_tcga_pan_can_atlas_2018` | RSEM, PanCanAtlas | RNA-seq | 484 |
| Sboner | GSE16560 | GPL5474 (DASL 6k cancer panel) | Targeted microarray | 281 |
| Belfast | GSE116918 | GPL25318 (Almac prostate array) | Microarray | 248 |
| Taylor (MSKCC) | GSE21034 / cBioPortal `prad_mskcc` | GPL10264 (Affymetrix exon array) | Microarray | 131 |
| Cambridge (CamCap) | GSE70768 | GPL10558 (Illumina HT-12 v4) | Microarray | 112 |
| Long | GSE54460 | GPL11154 (Illumina HiSeq 2000) | RNA-seq | 100 |
| Stockholm | GSE70769 | GPL10558 (Illumina HT-12 v4) | Microarray | 94 |
| Mortensen | GSE46602 | GPL570 (Affymetrix U133 Plus 2.0) | Microarray | 36 |
| **Total** | 8 cohorts | 7 distinct platforms | 2 RNA-seq, 6 microarray | **1,486** |

The set spans RNA-seq, Affymetrix arrays, Illumina beadchips and two targeted arrays (Almac,
DASL). Results that hold across all of them are unlikely to be platform artifacts.

### 4.2 Outcomes used

| Cohort | Endpoint used | Eligible patients | Events | Median time to event or censoring | Other endpoints in the data |
|---|---|---:|---:|---:|---|
| TCGA-PRAD | PFI (progression-free interval) | 484 | 91 | 26 months | OS, DSS, DFI |
| Sboner | Prostate cancer death | 281 | 165 | 100 months | OS |
| Belfast | BCR (biochemical recurrence) | 248 | 56 | 82 months | Metastasis (22 events) |
| Taylor | DFS (disease-free survival) | 131 | 27 | 46 months | None |
| Cambridge | BCR | 112 | 19 | 30 months | None |
| Long | BCR | 91 | 40 | 60 months | None |
| Stockholm | BCR | 92 | 45 | 58 months | None |
| Mortensen | BCR | 36 | 22 | 32 months | None |

Notes:

- **Endpoints differ by cohort and are not relabeled.** BCR, PFI, DFS and cancer death measure
  different things. Pooled results mean "risk of the cohort's endpoint", not one shared endpoint.
- **Sboner** is a watchful-waiting cohort with long follow-up and many prostate cancer deaths
  (165 of 281), so it carries the most events.
- **Belfast endpoint:** the main run uses BCR, matching the shared dev pipeline. Belfast also
  has metastasis. Patrick is confirming the endpoint for each cohort.
- Long has 100 samples, 91 with eligible BCR data. Stockholm has 94 samples, 92 eligible.

## 5. Cohorts not in the main set

### 5.1 Built cohorts without usable time-to-event outcomes

These cohorts were built with the shared pipelines. The table shows what outcome data each
pipeline found in the public deposit.

| Cohort | Accession | Patients | Patients with outcome status | Events | Patients with follow-up time | Reason not in main set |
|---|---|---:|---:|---|---:|---|
| CancerMap | GSE94767 | 134 | 0 | 0 (no status recorded) | 0 | No outcome data in the public deposit |
| CPC-GENE | GSE107299 | 213 | 0 | 0 (no status recorded) | 0 | No outcome data in the public deposit |
| Karnes | GSE62116 | 235 | 0 | 0 (no status recorded) | 0 | No outcome data in the public deposit |
| Den | GSE72291 | 139 | 0 | 0 (no status recorded) | 0 | No outcome data in the public deposit |
| Klein | GSE62667 | 182 | 0 | 0 (no status recorded) | 0 | No outcome data; also only 286 genes measured |
| Erho | GSE46691 | 545 | 545 | 212 metastasis | 0 | Status only, no follow-up time |
| Sun | GSE25136 | 79 | 79 | 39 recurrence | 0 | Status only, no follow-up time |
| Moscow | GSE229904 | 136 | 105 | 23 BCR | 0 | Status only, no follow-up time |
| DKFZ early-onset | EGAD00001004791 | 95 | 82 | 18 BCR | 0 | Status only, no follow-up time in the public files |
| Nakagawa | GSE10645 | 596 | 596 | 103 cancer deaths | 0 (time fields not verified) | Times not verified; only 886 genes, so 48 of 166 modules |

**Status-only cohorts (Erho, Sun, Moscow, DKFZ).** These have yes/no outcomes, so they could
support a simple event/no-event comparison (logistic model or AUC). They cannot support the
survival analysis used for the main set, because an event at 1 year and an event at 10 years
would count the same.

**Nakagawa.** The GEO deposit has time fields in years, but the pipeline has not verified how
they map to a clean event time, so they are left missing (team rule: missing data stays missing).
The platform also measures only 886 genes, which is too few to score most modules.

### 5.2 Cohorts not built

| Cohort | Reason |
|---|---|
| CIT | Build blocked: needs a pinned R / Bioconductor setup that has only been tested on Mac |
| CPGEA | Skipped by team decision (access restrictions) |
| FHCRC (Rubicz) | Skipped by team decision |
| SU2C | Skipped by team decision (metastatic tumors, not the primary-tumor question) |

### 5.3 Patient overlap

Erho, Karnes, Den and Klein are Decipher exon-array cohorts on the same platform (GPL5188), and
Erho, Karnes and Nakagawa come from Mayo Clinic. These cohorts may share patients, so even with
outcomes they could not all count as independent validation cohorts.

### 5.4 Supplementary scoring status

The cohorts outside the main set are not discarded. They show how modules behave on other
platforms, even though they cannot test prediction.

| Run | Cohorts | Patients | Status |
|---|---|---:|---|
| Main set (`pca_main8`) | 8 main cohorts | 1,486 | Done |
| Supplementary (`pca_all`) | 8 main + CancerMap, CPC-GENE, DKFZ, Moscow, Nakagawa, Sun | 2,739 | Done |
| Not yet scored | Erho, Karnes, Den, Klein | 1,101 | Built; can be added by re-running `pca_all_cohorts.py` if needed |

## 6. PCA scoring method

### 6.1 Steps

For each module in each cohort:

1. **Match genes.** Find the module's gene symbols in the cohort's gene annotation.
2. **One feature per gene.** When a gene has several probes or features, keep the one with the
   highest mean expression. Probes are never averaged (team rule).
3. **Drop constant genes.** Genes with zero variance across patients are removed.
4. **Log scale.** If the deposited values are not already on a log scale (maximum above 50),
   apply `log2(x + 1)`.
5. **Minimum size.** If fewer than 5 module genes remain, the module is not scored in that cohort.
6. **Standardize.** Z-score each gene across patients (mean 0, SD 1), so highly expressed genes
   do not dominate.
7. **PCA.** Take the first principal component (PC1) as the module score.
8. **Orient.** PCA signs are arbitrary. Flip the score so it correlates positively with the mean
   of the z-scored genes: a higher score means higher expression of the module.
9. **Scale.** Rescale the score to mean 0 and SD 1 within the cohort, so hazard ratios are
   "per 1 SD of module score" and comparable across cohorts.

### 6.2 Transforms applied per cohort

| Cohort | Transform before PCA | Reason |
|---|---|---|
| TCGA-PRAD | None | Already log scale |
| Sboner | None | Already log scale |
| Belfast | None | Already log scale (log microarray) |
| Taylor | `log2(x + 1)` | Deposited values are not log-scaled (max > 50) |
| Cambridge | None | Already log scale |
| Long | `log2(x + 1)` | Deposited values are not log-scaled (max > 50) |
| Stockholm | None | Already log scale |
| Mortensen | None | Already log scale |

### 6.3 Why PCA

- PC1 is the single direction that captures the most shared variation among a module's genes,
  so it is a data-driven summary that needs no reference gene weights.
- It is the method Patrick's engine already used, so scores match across the team.
- Each module's PC1 variance (Section 7.2) also shows how coherent the module is in bulk data.

A limitation: in bulk tissue, PC1 can also pick up tumor purity or cell-type mix, not only the
biology the module was named after. This matters for interpreting labels (see Section 10).

## 7. PCA score quality checks

### 7.1 Module coverage

| Cohort | Genes on platform | Modules scored (of 166) |
|---|---:|---:|
| Long | 23,280 | 136 |
| Taylor | 19,306 | 135 |
| Mortensen | 20,462 | 135 |
| TCGA-PRAD | 19,072 | 134 |
| Cambridge | 29,604 | 133 |
| Stockholm | 29,608 | 133 |
| Belfast | 17,650 | 131 |
| Sboner | 6,100 | 114 |

- **28 modules can never be scored** because the module itself has fewer than 5 genes:
  L1, L3, L15, L20, L26, L27, L29, L31, L33, L34, L35, L38, L43, L44, L46, L47, L48, L49, L50,
  L53, L54, L56, L57, L93, L97, L98, L102, L146.
- **114 modules are scored in all 8 cohorts.**
- **Sboner is the weakest cohort for coverage.** Its targeted 6k panel measures only part of each
  module. For example, L12 has 65 of 150 genes in Sboner versus 132–147 elsewhere, so Sboner
  scores are noisier versions of the same modules.

### 7.2 How much of each module PC1 captures

| Cohort | Lowest | Median | Highest |
|---|---:|---:|---:|
| Taylor | 23% | 36% | 87% |
| Long | 13% | 34% | 85% |
| TCGA-PRAD | 11% | 26% | 87% |
| Cambridge | 9% | 23% | 72% |
| Mortensen | 11% | 22% | 92% |
| Belfast | 13% | 20% | 59% |
| Stockholm | 6% | 16% | 82% |
| Sboner | 8% | 14% | 51% |

Higher values mean the module's genes move together tightly in that cohort. Small, tight modules
score highest (for example L16 metallothionein, 87% in Taylor); large or loose modules score lower.
Sboner and Stockholm are lowest overall, consistent with partial coverage and array noise.

### 7.3 Do the scores behave sensibly?

In TCGA, related modules correlate as expected:

| Pair | Correlation (r) |
|---|---:|
| L12 cell division vs L11 DNA replication | 0.87 |
| L58 AR pathway vs L60 | 0.86 |
| L60 vs L16 metallothionein | 0.63 |
| L12 vs L60 | −0.51 |
| L12 vs L58 | −0.42 |

Proliferation modules move together and opposite to AR/luminal modules. This matches known
prostate cancer biology: higher-grade tumors divide more and are less differentiated.

## 8. Unadjusted Cox method

Run with `module_scores.py` followed by `module_analysis.py` on the 8 cohorts:

1. **Per cohort, per module:** a Cox proportional-hazards model of the cohort's endpoint on the
   module score alone. This gives a hazard ratio (HR) per 1 SD of score, a p-value and a C-index.
2. **Multiple testing:** Benjamini–Hochberg FDR across modules within each cohort (q-value).
3. **Pooling:** a DerSimonian–Laird random-effects meta-analysis across the 8 cohorts, with I²
   for between-cohort heterogeneity, then FDR across modules.

HR > 1 means a higher module score goes with higher risk; HR < 1 means lower risk.
C-indices are in-sample (not cross-validated).

## 9. Unadjusted Cox results

### 9.1 Significant modules per cohort (FDR q < 0.05)

| Cohort | Endpoint | Events | Modules scored | Significant modules |
|---|---|---:|---:|---:|
| Sboner | Prostate cancer death | 165 | 114 | 31 |
| TCGA-PRAD | PFI | 91 | 134 | 29 |
| Stockholm | BCR | 45 | 133 | 21 |
| Belfast | BCR | 56 | 131 | 2 |
| Cambridge | BCR | 19 | 133 | 1 |
| Mortensen | BCR | 22 | 135 | 1 |
| Long | BCR | 40 | 136 | 0 |
| Taylor | DFS | 27 | 135 | 0 |

Cohorts with more events have more statistical power, so they find more associations.
Pooling the 8 cohorts (Section 9.2) gives a combined answer.

### 9.2 Top 20 modules, pooled across the 8 cohorts

| Module | Cohorts scored | Pooled HR per SD (95% CI) | q | I² | Same direction |
|---|---:|---|---:|---:|---:|
| L60 · labelled "Neuroendocrine" | 8 | 0.63 (0.57–0.69) | 1e-21 | 0% | 8/8 |
| L16 · Metallothionein | 8 | 0.72 (0.66–0.78) | 2.2e-11 | 0% | 8/8 |
| L58 · AR pathway | 8 | 0.72 (0.65–0.80) | 6e-08 | 16% | 8/8 |
| L12 · Cycling kinase | 8 | 1.45 (1.27–1.65) | 1.1e-06 | 61% | 8/8 |
| L61 · PI3K pathway | 8 | 0.78 (0.71–0.85) | 1.2e-06 | 0% | 6/8 |
| L155 · Club | 8 | 1.21 (1.10–1.32) | 0.00093 | 0% | 7/8 |
| L140 · Ubiquitination | 8 | 1.30 (1.13–1.50) | 0.0049 | 48% | 7/8 |
| L59 · AR pathway | 8 | 0.81 (0.71–0.91) | 0.0083 | 38% | 7/8 |
| L165 · De-differentiation | 8 | 1.19 (1.07–1.31) | 0.012 | 14% | 7/8 |
| L11 · DNA replication | 8 | 1.33 (1.12–1.57) | 0.013 | 68% | 7/8 |
| L147 · ECM | 8 | 1.27 (1.09–1.48) | 0.024 | 56% | 8/8 |
| L66 · Stress response | 8 | 0.82 (0.72–0.93) | 0.024 | 37% | 7/8 |
| L9 · MHC class II | 8 | 1.23 (1.08–1.41) | 0.024 | 45% | 6/8 |
| L127 · Autophagy | 8 | 1.21 (1.07–1.36) | 0.024 | 29% | 7/8 |
| L72 · Luminal | 8 | 0.80 (0.69–0.92) | 0.025 | 58% | 7/8 |
| L95 · TGFB pathway | 7 | 0.84 (0.75–0.94) | 0.028 | 0% | 5/7 |
| L144 · MYC pathway | 8 | 1.21 (1.06–1.38) | 0.034 | 42% | 6/8 |
| L92 · WNT pathway | 8 | 1.23 (1.07–1.43) | 0.036 | 59% | 7/8 |
| L82 · ECM | 8 | 0.87 (0.79–0.96) | 0.036 | 9% | 6/8 |
| L62 · AR pathway | 8 | 0.85 (0.76–0.95) | 0.036 | 33% | 6/8 |

I² is the share of variation between cohorts beyond chance: 0% means the cohorts agree fully.
Module labels come from CampLab's module annotation table. L95 is scored in 7 cohorts because
Sboner's panel has too few of its genes.

### 9.3 Focus module L12 (cell division) by cohort

| Cohort | Genes used | HR per SD (95% CI) | p | q | C-index |
|---|---:|---|---:|---:|---:|
| TCGA-PRAD | 142/150 | 1.74 (1.43–2.10) | 1.9e-08 | 1.3e-06 | 0.66 |
| Sboner | 65/150 | 1.45 (1.27–1.65) | 2.2e-08 | 2.5e-06 | 0.61 |
| Stockholm | 132/150 | 1.55 (1.25–1.91) | 5.6e-05 | 0.0019 | 0.65 |
| Cambridge | 132/150 | 1.84 (1.37–2.45) | 4.2e-05 | 0.0056 | 0.66 |
| Mortensen | 147/150 | 1.56 (1.10–2.22) | 0.013 | 0.081 | 0.64 |
| Taylor | 147/150 | 1.51 (1.06–2.14) | 0.022 | 0.46 | 0.64 |
| Belfast | 141/150 | 1.15 (0.89–1.47) | 0.28 | 0.82 | 0.54 |
| Long | 145/150 | 1.05 (0.83–1.31) | 0.70 | 0.95 | 0.59 |

L12 points toward higher risk in all 8 cohorts and is significant (q < 0.05) in 4 of them.

### 9.4 Focus module L60 by cohort

| Cohort | Genes used | HR per SD (95% CI) | p | q | C-index |
|---|---:|---|---:|---:|---:|
| TCGA-PRAD | 59/63 | 0.58 (0.47–0.71) | 8.4e-08 | 3.8e-06 | 0.66 |
| Sboner | 26/63 | 0.66 (0.57–0.77) | 7.9e-08 | 4.5e-06 | 0.63 |
| Belfast | 59/63 | 0.56 (0.43–0.73) | 1.3e-05 | 0.0017 | 0.67 |
| Stockholm | 58/63 | 0.61 (0.45–0.83) | 0.0019 | 0.016 | 0.65 |
| Cambridge | 58/63 | 0.47 (0.29–0.78) | 0.0034 | 0.15 | 0.71 |
| Mortensen | 62/63 | 0.66 (0.40–1.09) | 0.10 | 0.22 | 0.59 |
| Taylor | 59/63 | 0.59 (0.41–0.86) | 0.0051 | 0.35 | 0.69 |
| Long | 59/63 | 0.80 (0.60–1.08) | 0.15 | 0.93 | 0.56 |

L60 points toward lower risk in all 8 cohorts with no heterogeneity (I² 0%) and is significant
(q < 0.05) in 4 of them.

### 9.5 Interpretation

1. **Cell division means higher risk.** L12 (cycling kinase) and L11 (DNA replication) are the
   strongest risk modules. This matches the known prognostic value of proliferation in prostate
   cancer.
2. **AR / luminal differentiation means lower risk.** L60, L16, L58, L59 and L72 are protective.
   L60, L16 and L58 are the most consistent (I² 0–16%, same direction in 8/8 cohorts).
3. **These are unadjusted associations.** Whether the modules add information beyond Gleason
   grade and stage is tested in the team's adjusted Cox models (Patrick) and the prediction
   models (Will and Deep).

## 10. The L60 label

L60 is labelled "Neuroendocrine" in the module annotation, but:

- its genes are luminal / AR-regulated genes (for example NKX3-1, SLC45A3, CD38, DPP4);
- its score correlates with the AR module L58 at r = 0.86 in TCGA;
- it is protective, while neuroendocrine features are usually linked to aggressive disease.

The classic neuroendocrine markers are in **L166**, which is not consistently associated with
outcome (pooled HR 1.11, 95% CI 0.90–1.38, q = 0.53, I² 79%, same direction in 5 of 8 cohorts).
**We should confirm the L60 label with CampLab** before presenting it as a neuroendocrine result.

## 11. Limitations

- **Unadjusted models.** These results do not account for Gleason grade, stage or age.
- **Mixed endpoints.** Pooling BCR, PFI, DFS and cancer death assumes modules act similarly on
  each. The per-cohort tables show each cohort, so readers can judge this.
- **In-sample C-indices.** These are optimistic; cross-validated performance is part of the
  prediction-model work.
- **Platform coverage.** Sboner measures only part of many modules.
- **Bulk tissue.** PC1 in bulk data may reflect cell-type mix or purity as well as the module's
  biology.
- **Endpoint confirmation pending** (Patrick), especially Belfast BCR versus metastasis.

## 12. Open decisions

| Decision | Owner | Status |
|---|---|---|
| Belfast endpoint for the main analysis (BCR or metastasis) | Patrick / team | Pending |
| L60 label ("Neuroendocrine" or luminal/AR) | CampLab | To ask at the client meeting |
| Whether to commit the module gene lists (`modules/camplab_modules.csv`, unpublished) | Tareq / Josh | Pending; not committed |
| Whether to score Erho, Karnes, Den, Klein as supplementary | Team | Optional |

## 13. Reproduce

The module gene lists (`modules/camplab_modules.csv`) are not in the repository; place them
there locally first.

PCA scores and figures:

```
python -m ds_bu_bioinformatics.pca_all_cohorts --data-dir data/full-validation --modules modules/camplab_modules.csv --output-dir data/analysis/pca_main8 --snapshot tcga-prad-v2 --snapshot sboner-v2 --snapshot belfast-v1 --snapshot taylor-v2 --snapshot cambridge-v2 --snapshot long-v1 --snapshot stockholm-v1 --snapshot mortensen-v1
python scripts/plot_pca_results.py --pca-dir data/analysis/pca_main8 --data-dir data/full-validation
```

The Cox results in Section 9 come from `module_scores.py` followed by `module_analysis.py` on the
same 8 cohorts (see `docs/module_analysis.md`).

### Outputs (not committed; `data/` is gitignored)

| File | Contents |
|---|---|
| `<cohort>_scores.csv` | One row per patient, one column per scored module |
| `coverage.csv` | Per cohort and module: genes in module, genes used, scored or not, PC1 variance |
| `cohorts.csv` | Per cohort: samples, genes, transform, modules scored, outcomes |
| `summary.md` | The cohort summary table |
| `figures/1_pca_explainer.png` | How the 142 measured genes of L12 become one score per patient (TCGA), colored by Gleason |
| `figures/2_module_coverage.png` | Share of each module's genes measured, per cohort |
| `figures/3_pc1_variance.png` | PC1 variance per module, per cohort |
| `figures/4_scores_heatmap.png` | TCGA patients × focus modules |
