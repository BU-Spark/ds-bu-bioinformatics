# Prediction testing across cohorts

Question: do CampLab atlas modules predict outcomes in bulk cohorts, and better than individual genes, the
Decipher gene set, or clinical variables? Results from November 29-30, 2026 on the locally rebuilt cohorts, using
PCA module scores (`pca_all_cohorts`). Mansur's GSVA scores were also tested (see below).

## Commands

Setup. The commands below read cohort snapshots from `data/processed/<snapshot>` (see [rebuilding.md](rebuilding.md)) and
PCA module scores. Build the scores first, using the CampLab module file in `modules/camplab_modules.csv`:

```bash
uv run python -m ds_bu_bioinformatics.pca_all_cohorts --data-dir data --modules modules/camplab_modules.csv \
    --output-dir data/analysis/camplab_scores
```

This writes one `<snapshot>_scores.csv` per cohort (the scores-only PCA run, see [module_scoring.md](module_scoring.md)). The Erho classification and the random-forest and
gradient-boosting models also need scikit-learn and scikit-survival, which are not in the lockfile: prefix those commands
with `uv run --with scikit-survival`. Tests for these modules skip themselves when scikit-learn is missing.

```bash
# Per-cohort repeated CV (ridge/lasso Cox, RSF, GBM) and leave-one-cohort-out with a clinical baseline
uv run python -m ds_bu_bioinformatics.prediction_eval --scores-dir data/analysis/camplab_scores \
    --output-dir data/analysis/prediction_camplab
# Pooled stratified Cox, all cohorts, and BCR cohorts only
uv run python -m ds_bu_bioinformatics.pooled_cv --scores-dir data/analysis/camplab_scores --output-dir data/analysis/pooled_cv_all
uv run python -m ds_bu_bioinformatics.pooled_cv --scores-dir data/analysis/camplab_scores --endpoint-group bcr --output-dir data/analysis/pooled_cv_bcr
# Erho metastasis classification (AUC)
uv run python -m ds_bu_bioinformatics.classification_eval --output-dir data/analysis/erho_classification
```

Random survival forest and gradient boosting need scikit-survival (`uv run --with scikit-survival`).
Each cohort keeps its own endpoint (TCGA PFI, Taylor DFS, Sboner PCSM, BCR elsewhere); endpoints are never relabeled.
Biology groups (proliferation, AR, luminal/secretory, stress, stroma/EMT, immune) are defined from the atlas annotation
labels in `modules/camplab_modules_info.csv`. The 13 priority modules are `L12 L156 L15 L18 L20 L24 L58 L60 L64 L72
L97 L164 L166`, those scorable in every pooled cohort.

## Results

1. **Per cohort (underpowered).** Averaged over cohorts, modules add about +0.01 C-index over age/Gleason/stage with
   ridge, lasso, random survival forest and gradient boosting. Gains appear in TCGA, Belfast and Stockholm and not in
   cohorts with 19 to 27 events.
2. **Leave-one-cohort-out.** Train on the other cohorts, test on the held-out one. Mean C-index: Gleason alone 0.668,
   all modules 0.666, modules + Gleason 0.691, biology groups + Gleason 0.702. Modules alone only match Gleason.
3. **Pooled model (study-stratified Cox), the better-powered test.** Mean held-out C-index gain over Gleason:

| Added to Gleason | All 8 cohorts (1,472 pts, 465 events) | BCR cohorts only (577 pts, 182 events) |
|---|---:|---:|
| 13 priority modules | +0.042 | +0.048 |
| 6 biology groups | +0.035 | +0.047 |
| Decipher gene set | +0.037 | +0.046 |
| Top individual genes | +0.060 (77 genes) | +0.078 (200 genes) |
| Modules + Decipher | +0.047 | +0.055 |

   Likelihood-ratio tests of modules over Gleason give p < 1e-4 in every pool. Adding T3+ stage to the baseline changes
   the gains little (13 modules +0.041). Per-cohort numbers: `data/analysis/presentation_table.md`.
4. **Erho metastasis classification.** AUC 0.722 (Gleason) to 0.760 with PCA modules; only +0.011 with GSVA scores.

## Conclusions

- Modules carry a consistent, modest signal over Gleason and stage (about +0.04 C-index in pooled models), and roughly
  match the Decipher gene set with 13 features against 1.
- Individual genes did better than modules in the pooled models. This is with many more features and the biggest
  gains in the smallest cohorts; modules remain more compact and interpretable.
- Findings are the same across model types and across PCA and GSVA scoring.

## Caveats

- Several cohorts have under 30 events; Sboner and Erho were sampled by outcome.
- Patient overlap between studies is unchecked beyond sample/patient ID matching (no shared IDs found). Known overlaps
  involve cohorts not used here (Sboner/Setlur, Long/CPC-GENE, the Mayo studies).
- The cross-cohort baselines use Gleason only (the one covariate recorded everywhere); pooled models mix endpoints
  except in the BCR-only pool; p-values treat patients as independent.
- Only 77 genes are shared by all 8 cohorts (Sboner's targeted panel), so the gene comparison is strongest in the
  BCR-only pool (200 genes).
- Decipher gene directions were learned in Erho, so Decipher is excluded from the Erho test.
