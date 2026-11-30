# PCA module scores: main analysis set (8 cohorts)

This document describes the final PCA module scoring for the CampLab project. It covers
which cohorts form the main analysis set and why, how the scores are computed, quality checks
on the scores, and what the scores show when tested against patient outcomes.

## 1. Summary

| Item | Value |
|---|---|
| Modules | 166 CampLab single-cell atlas modules (L1–L166), 12,680 genes in total |
| Main analysis set | 8 cohorts, 1,486 patients |
| Cohorts built but not in the main set | 10 (plus 4 not built) |
| Modules scorable in at least one main cohort | 138 of 166 (28 modules have fewer than 5 genes) |
| Modules scorable in all 8 main cohorts | 114 |
| Scoring method | PC1 of z-scored module genes, signed toward higher expression, SD 1 within each cohort |
| Modules associated with outcome (pooled, FDR q < 0.05, unadjusted) | 25 of 138 |
| Modules associated after Gleason/stage adjustment (pooled, FDR q < 0.05) | 0 of 138 |

**In one sentence:** module scores track outcome strongly and consistently across the 8 cohorts
(cell-division modules mean higher risk, AR/luminal modules mean lower risk), but most of that
signal overlaps with Gleason grade and stage. Whether modules add value beyond them is the
question for the biomarker-modeling phase.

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
| **Total** | | | | **1,486** |

The set spans RNA-seq, Affymetrix arrays, Illumina beadchips and two targeted arrays (Almac,
DASL). Results that hold across all of them are unlikely to be platform artifacts.

### 4.2 Outcomes used

| Cohort | Endpoint used | Eligible patients | Events | Median time to event or censoring | Other endpoints available |
|---|---|---:|---:|---:|---|
| TCGA-PRAD | PFI (progression-free interval) | 484 | 91 | 26 months | OS, DSS, DFI |
| Sboner | Prostate cancer death | 281 | 165 | 100 months | OS |
| Belfast | BCR (biochemical recurrence) | 248 | 56 | 82 months | Metastasis (22 events) |
| Taylor | DFS (disease-free survival) | 131 | 27 | 46 months | — |
| Cambridge | BCR | 112 | 19 | 30 months | — |
| Long | BCR | 91 | 40 | 60 months | — |
| Stockholm | BCR | 92 | 45 | 58 months | — |
| Mortensen | BCR | 36 | 22 | 32 months | — |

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

| Cohort | Accession | Patients | Outcome status known | Events | Follow-up time known | Reason not in main set |
|---|---|---:|---:|---:|---:|---|
| CancerMap | GSE94767 | 134 | 0 | — | 0 | No outcome data in the public deposit |
| CPC-GENE | GSE107299 | 213 | 0 | — | 0 | No outcome data in the public deposit |
| Karnes | GSE62116 | 235 | 0 | — | 0 | No outcome data in the public deposit |
| Den | GSE72291 | 139 | 0 | — | 0 | No outcome data in the public deposit |
| Klein | GSE62667 | 182 | 0 | — | 0 | No outcome data; also only 286 genes measured |
| Erho | GSE46691 | 545 | 545 | 212 metastasis | 0 | Status only, no follow-up time |
| Sun | GSE25136 | 79 | 79 | 39 recurrence | 0 | Status only, no follow-up time |
| Moscow | GSE229904 | 136 | 105 | 23 BCR | 0 | Status only, no follow-up time |
| DKFZ early-onset | EGAD00001004791 | 95 | 82 | 18 BCR | 0 | Status only, no follow-up time in the public files |
| Nakagawa | GSE10645 | 596 | 596 | 103 cancer deaths | 0 (not verified) | Times not verified; only 886 genes, so 48 of 166 modules |

**Status-only cohorts (Erho, Sun, Moscow, DKFZ).** These have yes/no outcomes, so they could
support a simple event/no-event comparison (logistic model or AUC). They cannot support the
survival analysis used for the main set, because an event at 1 year and an event at 10 years
would count the same. They are candidates for a separate classification analysis if the team
wants one.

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

## 6. Scoring method

### 6.1 Steps

For each module in each cohort:

1. **Match genes.** Find the module's gene symbols in the cohort's gene annotation.
2. **One feature per gene.** When a gene has several probes or features, keep the one with the
   highest mean expression. Probes are never averaged (team rule).
3. **Drop constant genes.** Genes with zero variance across patients are removed.
4. **Log scale.** If the deposited values are not already on a log scale (maximum above 50),
   apply `log2(x + 1)`. RNA-seq raw counts would use `log2(CPM + 1)`; none of the main 8 need it.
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
biology the module was named after. This matters for interpreting labels (see Section 11).

## 7. Score quality checks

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

## 8. Outcome analysis method

Run with `module_scores.py` followed by `module_analysis.py` on the 8 cohorts:

1. **Per cohort, per module:** a Cox proportional-hazards model of the cohort's endpoint on the
   module score. This gives a hazard ratio (HR) per 1 SD of score, a p-value and a C-index.
2. **Multiple testing:** Benjamini–Hochberg FDR across modules within each cohort (q-value).
3. **Clinical adjustment:** the same model with clinical covariates added (Section 8.1), plus a
   likelihood-ratio (LR) test of whether the module adds information beyond the clinical model,
   and the change in C-index.
4. **Pooling:** a DerSimonian–Laird random-effects meta-analysis across cohorts, with I² for
   between-cohort heterogeneity, then FDR across modules.

### 8.1 Clinical models

| Cohort | Covariates | Complete cases | Events | Events per covariate | Clinical-only C-index |
|---|---|---:|---:|---:|---:|
| TCGA-PRAD | age, grade group, pT3+, N1 | 409 | 82 | 16.4 | 0.72 |
| Belfast | age, Gleason 8+, clinical T3+ | 223 | 51 | 12.8 | 0.61 |
| Stockholm | grade group, pT3+ | 89 | 44 | 14.7 | 0.76 |
| Taylor | grade group, pT3+ | 130 | 27 | 9.0 | 0.83 |
| Cambridge | age, grade group, pT3+ | 111 | 19 | 4.8 | 0.76 |
| Long | — | — | — | — | — |
| Mortensen | — | — | — | — | — |
| Sboner | — | — | — | — | — |

- Adjusted models were possible in 5 cohorts. Long, Mortensen and Sboner have no clinical
  covariate mapping yet, so their results are unadjusted only.
- Cambridge and Taylor have fewer than 10 events per covariate, so their adjusted estimates are
  less stable.
- C-indices are in-sample (not cross-validated).

## 9. Results

### 9.1 Significant modules per cohort (FDR q < 0.05)

| Cohort | Modules scored | Significant, unadjusted | Significant, adjusted |
|---|---:|---:|---:|
| TCGA-PRAD | 134 | 29 | 0 |
| Sboner | 114 | 31 | not fit* |
| Stockholm | 133 | 21 | 0 |
| Belfast | 131 | 2 | 3 |
| Cambridge | 133 | 1 | 0 |
| Mortensen | 135 | 1 | not fit* |
| Long | 136 | 0 | not fit* |
| Taylor | 135 | 0 | 0 |

\* No covariate mapping, so no adjusted model was fit.

The cohorts with the most events (Sboner, TCGA, Stockholm) find the most associations, as
expected from statistical power. Belfast is the only cohort with modules significant after
adjustment.

### 9.2 Top modules, pooled across the 8 cohorts

| Module | k | Pooled HR per SD (95% CI) | q | I² | Same direction | Adjusted pooled HR (95% CI) | Adjusted q |
|---|---:|---|---:|---:|---:|---|---:|
| L60 · labelled "Neuroendocrine" | 8 | 0.63 (0.57–0.69) | 1e-21 | 0% | 8/8 | 0.74 (0.60–0.91) | 0.21 |
| L16 · Metallothionein | 8 | 0.72 (0.66–0.78) | 2.2e-11 | 0% | 8/8 | 0.81 (0.67–0.98) | 0.33 |
| L58 · AR pathway | 8 | 0.72 (0.65–0.80) | 6e-08 | 16% | 8/8 | 0.84 (0.66–1.07) | 0.68 |
| L12 · Cycling kinase | 8 | 1.45 (1.27–1.65) | 1.1e-06 | 61% | 8/8 | 1.32 (1.12–1.56) | 0.14 |
| L61 · PI3K pathway | 8 | 0.78 (0.71–0.85) | 1.2e-06 | 0% | 6/8 | 0.83 (0.72–0.95) | 0.21 |
| L155 · Club | 8 | 1.21 (1.10–1.32) | 0.00093 | 0% | 7/8 | 1.09 (0.96–1.23) | 0.74 |
| L140 · Ubiquitination | 8 | 1.30 (1.13–1.50) | 0.0049 | 48% | 7/8 | 1.08 (0.94–1.23) | 0.9 |
| L59 · AR pathway | 8 | 0.81 (0.71–0.91) | 0.0083 | 38% | 7/8 | 0.84 (0.74–0.96) | 0.22 |
| L165 · De-differentiation | 8 | 1.19 (1.07–1.31) | 0.012 | 14% | 7/8 | 1.03 (0.90–1.17) | 0.97 |
| L11 · DNA replication | 8 | 1.33 (1.12–1.57) | 0.013 | 68% | 7/8 | 1.16 (0.97–1.38) | 0.56 |
| L147 · ECM | 8 | 1.27 (1.09–1.48) | 0.024 | 56% | 8/8 | 1.13 (0.99–1.29) | 0.47 |
| L66 · Stress response | 8 | 0.82 (0.72–0.93) | 0.024 | 37% | 7/8 | 0.82 (0.71–0.94) | 0.21 |
| L9 · MHC class II | 8 | 1.23 (1.08–1.41) | 0.024 | 45% | 6/8 | 1.07 (0.84–1.35) | 0.97 |
| L127 · Autophagy | 8 | 1.21 (1.07–1.36) | 0.024 | 29% | 7/8 | 1.09 (0.92–1.29) | 0.9 |
| L72 · Luminal | 8 | 0.80 (0.69–0.92) | 0.025 | 58% | 7/8 | 0.83 (0.73–0.96) | 0.22 |
| L95 · TGFB pathway | 7 | 0.84 (0.75–0.94) | 0.028 | 0% | 5/7 | 0.93 (0.81–1.07) | 0.9 |
| L144 · MYC pathway | 8 | 1.21 (1.06–1.38) | 0.034 | 42% | 6/8 | 1.14 (1.01–1.29) | 0.38 |
| L92 · WNT pathway | 8 | 1.23 (1.07–1.43) | 0.036 | 59% | 7/8 | 1.18 (1.04–1.35) | 0.22 |
| L82 · ECM | 8 | 0.87 (0.79–0.96) | 0.036 | 9% | 6/8 | 0.94 (0.82–1.08) | 0.97 |
| L62 · AR pathway | 8 | 0.85 (0.76–0.95) | 0.036 | 33% | 6/8 | 0.88 (0.78–1.00) | 0.47 |

HR > 1: a higher score goes with higher risk. HR < 1: a higher score goes with lower risk.
k = number of cohorts in which the module was scored. Adjusted pooling uses the 5 cohorts with
clinical models. Module labels come from CampLab's module annotation table.

### 9.3 Focus module L12 (cell division) by cohort

| Cohort | Genes used | HR per SD (95% CI) | q | C-index | Adjusted HR (95% CI) | Adds value beyond clinical (LR p) |
|---|---:|---|---:|---:|---|---:|
| TCGA-PRAD | 142/150 | 1.74 (1.43–2.10) | 1.3e-06 | 0.66 | 1.17 (0.94–1.47) | 0.17 |
| Sboner | 65/150 | 1.45 (1.27–1.65) | 2.5e-06 | 0.61 | — | — |
| Stockholm | 132/150 | 1.55 (1.25–1.91) | 0.0019 | 0.65 | 1.57 (1.21–2.04) | **0.0036** |
| Cambridge | 132/150 | 1.84 (1.37–2.45) | 0.0056 | 0.66 | 1.77 (1.23–2.56) | **0.006** |
| Mortensen | 147/150 | 1.56 (1.10–2.22) | 0.081 | 0.64 | — | — |
| Taylor | 147/150 | 1.51 (1.06–2.14) | 0.46 | 0.64 | 1.15 (0.80–1.65) | 0.47 |
| Belfast | 141/150 | 1.15 (0.89–1.47) | 0.82 | 0.54 | 1.16 (0.89–1.51) | 0.29 |
| Long | 145/150 | 1.05 (0.83–1.31) | 0.95 | 0.59 | — | — |

L12 points toward higher risk in all 8 cohorts. In Stockholm and Cambridge it still adds
information after Gleason and stage. In TCGA and Taylor its effect shrinks once grade is in the model.

### 9.4 Focus module L60 by cohort

| Cohort | Genes used | HR per SD (95% CI) | q | C-index | Adjusted HR (95% CI) | Adds value beyond clinical (LR p) |
|---|---:|---|---:|---:|---|---:|
| TCGA-PRAD | 59/63 | 0.58 (0.47–0.71) | 3.8e-06 | 0.66 | 0.84 (0.66–1.07) | 0.17 |
| Sboner | 26/63 | 0.66 (0.57–0.77) | 4.5e-06 | 0.63 | — | — |
| Belfast | 59/63 | 0.56 (0.43–0.73) | 0.0017 | 0.67 | 0.54 (0.41–0.72) | **2.4e-05** |
| Stockholm | 58/63 | 0.61 (0.45–0.83) | 0.016 | 0.65 | 0.84 (0.60–1.19) | 0.33 |
| Cambridge | 58/63 | 0.47 (0.29–0.78) | 0.15 | 0.71 | 0.64 (0.38–1.09) | 0.095 |
| Mortensen | 62/63 | 0.66 (0.40–1.09) | 0.22 | 0.59 | — | — |
| Taylor | 59/63 | 0.59 (0.41–0.86) | 0.35 | 0.69 | 0.89 (0.59–1.34) | 0.58 |
| Long | 59/63 | 0.80 (0.60–1.08) | 0.93 | 0.56 | — | — |

L60 points toward lower risk in all 8 cohorts with no heterogeneity (I² 0%). In Belfast it adds
strong information beyond the clinical model (C-index +0.09).

## 10. Interpretation

1. **Cell division means higher risk.** L12 (cycling kinase) and L11 (DNA replication) are the
   strongest risk modules. This matches the known prognostic value of proliferation in prostate
   cancer, which is the basis of cell-cycle progression tests.
2. **AR / luminal differentiation means lower risk.** L60, L16, L58, L59 and L72 are protective,
   and consistent across cohorts (I² 0–58%; 0–16% for L60, L16 and L58).
3. **Most of the signal overlaps with grade and stage.** After adjustment no module passes FDR
   in the pooled analysis. High-grade tumors are more proliferative and less differentiated, so
   module scores and Gleason grade partly measure the same thing.
4. **Some cohorts show added value.** L12 in Stockholm and Cambridge and L60 in Belfast stay
   significant beyond clinical variables. This is the lead for the biomarker-modeling phase:
   compare modules against clinical variables, single genes and existing signatures (such as
   Decipher), with cross-validation.

## 11. The L60 label

L60 is labelled "Neuroendocrine" in the module annotation, but:

- its genes are luminal / AR-regulated genes (for example NKX3-1, SLC45A3, CD38, DPP4);
- its score correlates with the AR module L58 at r = 0.86 in TCGA;
- it is protective, while neuroendocrine features are usually linked to aggressive disease.

The classic neuroendocrine markers are in **L166**, which is not consistently associated with
outcome (pooled HR 1.11, 95% CI 0.90–1.38; I² 79%; same direction in 5 of 8 cohorts).
**We should confirm the L60 label with CampLab** before presenting it as a neuroendocrine result.

## 12. Limitations

- **Mixed endpoints.** Pooling BCR, PFI, DFS and cancer death assumes modules act similarly on
  each. The per-cohort tables and forest plots show each cohort, so readers can judge this.
- **Partial adjustment.** Only 5 of 8 cohorts have clinical covariates mapped; Cambridge and
  Taylor have few events per covariate.
- **In-sample C-indices.** These are optimistic; cross-validated performance is part of the
  modeling phase.
- **Platform coverage.** Sboner measures only part of many modules.
- **Bulk tissue.** PC1 in bulk data may reflect cell-type mix or purity as well as the module's
  biology.
- **Endpoint confirmation pending** (Patrick), especially Belfast BCR versus metastasis.

## 13. Open decisions

| Decision | Owner | Status |
|---|---|---|
| Belfast endpoint for the main analysis (BCR or metastasis) | Patrick / team | Pending |
| L60 label ("Neuroendocrine" or luminal/AR) | CampLab | To ask at the client meeting |
| Whether to commit the module gene lists (`modules/camplab_modules.csv`, unpublished) | Tareq / Josh | Pending; not committed |
| Covariate mapping for Long, Mortensen, Sboner | Team | Not started |
| Whether to score Erho, Karnes, Den, Klein as supplementary | Team | Optional |
| Classification analysis for status-only cohorts (Erho, Sun, Moscow, DKFZ) | Team | Optional |

## 14. Reproduce

The module gene lists (`modules/camplab_modules.csv`) are not in the repository; place them
there locally first.

```
python -m ds_bu_bioinformatics.pca_all_cohorts --data-dir data/full-validation --modules modules/camplab_modules.csv --output-dir data/analysis/pca_main8 --snapshot tcga-prad-v2 --snapshot sboner-v2 --snapshot belfast-v1 --snapshot taylor-v2 --snapshot cambridge-v2 --snapshot long-v1 --snapshot stockholm-v1 --snapshot mortensen-v1
python scripts/plot_pca_results.py --pca-dir data/analysis/pca_main8 --data-dir data/full-validation
```

The outcome results in Sections 8–9 come from `module_scores.py` followed by `module_analysis.py`
on the same 8 cohorts (see `docs/module_analysis.md`).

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
