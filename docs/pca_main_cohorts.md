# PCA module scores: main analysis set (8 cohorts)

The final PCA module scores use **8 priority cohorts, 1,486 patients**. These are the
cohorts Patrick used for the Cox models. Every one of them has a verified time-to-event
outcome, so each module score can be tested against patient outcome.

The other built cohorts are still scored (in a separate supplementary run), but they are
not part of the main set. The reasons are below.

## Main set

| Cohort | Patients | Platform genes | Modules scored (of 166) | Median PC1 variance | Endpoint used (eligible, events) |
|---|---:|---:|---:|---:|---|
| TCGA-PRAD | 484 | 19,072 | 134 | 26% | PFI (484, 91) |
| Sboner | 281 | 6,100 | 114 | 14% | Prostate cancer death (281, 165) |
| Belfast | 248 | 17,650 | 131 | 20% | BCR (248, 56) |
| Taylor (MSKCC) | 131 | 19,306 | 135 | 36% | DFS (131, 27) |
| Cambridge | 112 | 29,604 | 133 | 23% | BCR (112, 19) |
| Long | 100 | 23,280 | 136 | 34% | BCR (91, 40) |
| Stockholm | 94 | 29,608 | 133 | 16% | BCR (92, 45) |
| Mortensen | 36 | 20,462 | 135 | 22% | BCR (36, 22) |
| **Total** | **1,486** | | | | |

Endpoints differ by cohort and are not relabeled. Patrick is confirming the final endpoint
per cohort. Belfast also has metastasis; the main run uses BCR, matching the shared dev pipeline.

## Why only 8 cohorts

The project question is whether module scores **predict outcome**. A cohort can answer that
only if it has (1) outcome data, (2) follow-up time for a survival model, and (3) enough
genes to score most modules. A cohort that fails any of these can still be scored, but it
cannot be used to test prediction.

| Cohort | Patients | Reason it is not in the main set |
|---|---:|---|
| CancerMap | 134 | No outcome data in the public deposit |
| CPC-GENE | 213 | No outcome data in the public deposit |
| DKFZ early-onset | 95 | No outcome data in the public deposit |
| Karnes (Mayo) | 235 | No time-to-event outcome in the public deposit |
| Den (Mayo) | 139 | No outcome data in GEO; exon-level array |
| Erho (Mayo) | 545 | No follow-up time in the public deposit, so no survival model |
| Sun | 79 | No follow-up time, so no survival model |
| Moscow | 136 | No follow-up time, so no survival model |
| Nakagawa (Mayo) | 596 | Follow-up times not verified; only 886 genes, so only 48 of 166 modules can be scored |
| Klein | 182 | Only 286 genes on the platform; no outcome data |
| CIT | — | Build blocked: needs a pinned R/Bioconductor setup (tested on Mac only) |
| CPGEA, FHCRC, SU2C | — | Not built: access restrictions or metastatic-only samples (not the primary-tumor question) |

Two more points:

- **Patient overlap.** Erho, Karnes, Nakagawa and Klein are all Mayo / Decipher-platform
  cohorts and likely share patients. They could not be counted as independent validation
  cohorts even if they had outcomes.
- **Nothing is thrown away.** All built cohorts are still scored with the same PCA method,
  so they can show how modules behave across platforms. They are just not used to test
  prediction.

## Method (same for every cohort)

For each module and cohort:

1. Match module gene symbols to the cohort; keep one feature per gene (highest mean).
   No averaging of probes.
2. Put values on a log scale: `log2(x + 1)` when the deposit is not already log-scale
   (Taylor and Long here).
3. Z-score each gene, run PCA, and keep PC1 as the module score.
4. Flip the sign so a higher score means higher expression of the module genes; scale to SD 1.
5. Skip a module when fewer than 5 of its genes are measured.

Scores come from `pca_all_cohorts.py`. They are identical to Patrick's `module_scores.py` scores
(same functions), but are written even for cohorts with no outcome.

## Results on the 8 cohorts (from `module_analysis.py`)

Cox model per module and cohort (hazard ratio per 1 SD of score), then a random-effects
meta-analysis across the 8 cohorts. HR > 1 means a higher score goes with higher risk.

| Module | Pooled HR (95% CI) | Same direction | I² | After Gleason/stage adjustment |
|---|---|---:|---:|---|
| L12 · Cycling kinase (cell division) | 1.45 (1.27–1.65) | 8/8 | 61% | 1.32 (1.12–1.56), q = 0.14 |
| L11 · DNA replication | 1.33 (1.12–1.57) | 7/8 | 68% | 1.16 (0.97–1.38) |
| L147 · ECM | 1.27 (1.09–1.48) | 8/8 | 56% | 1.13 (0.99–1.29) |
| L60 · labelled "Neuroendocrine" | 0.63 (0.57–0.69) | 8/8 | 0% | 0.74 (0.60–0.91), q = 0.21 |
| L16 · Metallothionein | 0.72 (0.66–0.78) | 8/8 | 0% | 0.81 (0.67–0.98) |
| L58 · AR pathway | 0.72 (0.65–0.80) | 8/8 | 16% | 0.84 (0.66–1.07) |

Main findings:

- **Cell-division modules (L12, L11) mean higher risk** in nearly every cohort.
- **AR/luminal-type modules (L60, L16, L58) mean lower risk**, very consistently (I² 0–16%).
- **After adjusting for Gleason grade and stage, no module passes FDR** (best: L12, q = 0.14).
  The modules mostly carry the same information as grade and stage. Whether they add
  value is the question for the biomarker-modeling step.
- **L60 label:** L60 is labelled "Neuroendocrine", but its genes are luminal/AR genes
  (NKX3-1, SLC45A3, CD38, DPP4), and its score tracks the AR module L58 (r = 0.86 in TCGA). The real neuroendocrine markers are in L166, which is
  inconsistent across cohorts (I² 85%). The label should be checked with CampLab.

Adjusted models were possible in 5 cohorts (TCGA, Belfast, Taylor, Cambridge, Stockholm).
Long, Mortensen and Sboner have no clinical covariate mapping yet, so their results are
unadjusted only. Cambridge and Taylor have fewer than 10 events per covariate, so their
adjusted estimates are less stable.

## Reproduce

```
python -m ds_bu_bioinformatics.pca_all_cohorts --data-dir data/full-validation --modules modules/camplab_modules.csv --output-dir data/analysis/pca_main8 --snapshot tcga-prad-v2 --snapshot sboner-v2 --snapshot belfast-v1 --snapshot taylor-v2 --snapshot cambridge-v2 --snapshot long-v1 --snapshot stockholm-v1 --snapshot mortensen-v1
python scripts/plot_pca_results.py --pca-dir data/analysis/pca_main8 --data-dir data/full-validation
```

Outputs (not committed; `data/` is gitignored): one `<cohort>_scores.csv` per cohort
(patients × modules), `coverage.csv`, `cohorts.csv`, `summary.md`, and `figures/`:

1. `1_pca_explainer.png`: how the 142 measured genes of L12 become one score per patient (TCGA).
2. `2_module_coverage.png`: share of each module's genes measured, per cohort.
3. `3_pc1_variance.png`: how much of each module PC1 captures, per cohort.
4. `4_scores_heatmap.png`: TCGA patients × focus modules.
