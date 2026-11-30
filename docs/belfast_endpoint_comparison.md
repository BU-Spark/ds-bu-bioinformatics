# Belfast: BCR vs metastasis

Belfast (GSE116918) is the only cohort in the project that records both biochemical recurrence
(BCR) and metastasis. The team uses **BCR as the primary endpoint** everywhere, matching the shared
dev pipeline and the 8-cohort results. This document reports **metastasis as a secondary,
Belfast-only endpoint**, computed on the same data so the two can be compared directly.

## Summary

- The AR/luminal modules **L58** and **L60** go with lower risk on **both** endpoints, and the effect
  is **stronger for metastasis** (HR about 0.4 per SD) than for BCR (about 0.56).
- On BCR, **L60, L58 and L16 stay significant after adjusting** for age, Gleason 8+ and clinical T3+.
- On metastasis, L58 and L60 pass FDR before adjustment but **not after** (closest: L58, q = 0.057).
  With only 22 metastases, the adjusted model has fewer than 10 events per parameter.
- **L12 (proliferation) is not associated with either endpoint in Belfast**, unlike most other
  cohorts. Belfast is biopsy tissue from patients treated with radiotherapy and ADT, which may explain this.

This is a single cohort with few metastasis events, so treat it as a supporting, exploratory result.

## Data

| Item | Value |
|---|---|
| Cohort | Belfast, GSE116918 (Jain et al., Ann Oncol 2018); radiotherapy with ADT |
| Snapshot | `data/full-validation/processed/belfast-v1` (shared dev pipeline) |
| Module scores | `belfast-v1_scores.csv` from `pca_all_cohorts` (8-cohort main run); 131 of 166 modules scored |
| Patients | 248 (all eligible for both endpoints) |
| BCR | 56 events (primary endpoint) |
| Metastasis | 22 events (secondary endpoint) |
| Adjusted models | age, Gleason 8+, clinical T3+; 223 patients with complete data (51 BCR events, 22 metastases) |

**Same build, same scores:** both endpoints use the same snapshot and the same PCA scores, so any
difference between them comes from the endpoint, not the data processing. (Slide 23 of the 11/30
deck used an earlier Belfast build from Nov 15; its metastasis results are almost identical to these.)

## Results

### Modules passing FDR (q < 0.05, of 131)

| Endpoint | Unadjusted | Adjusted |
|---|---|---|
| BCR | 2: L58, L60 | 3: L16, L58, L60 |
| Metastasis | 2: L58, L60 | 0 |

### Hazard ratio per SD of module score (95% CI)

| Module | Endpoint | Unadjusted | Adjusted | Events, high vs low score |
|---|---|---|---|---|
| L58 · AR pathway | BCR | 0.56 (0.42–0.75), q = 0.004 | 0.54 (0.40–0.74), q = 0.007 | 18 vs 38 |
| L58 · AR pathway | Metastasis | 0.38 (0.24–0.60), q = 0.005 | 0.43 (0.26–0.68), n.s. | 4 vs 18 |
| L60 · "Neuroendocrine" | BCR | 0.56 (0.43–0.73), q = 0.002 | 0.54 (0.41–0.72), q = 0.003 | 17 vs 39 |
| L60 · "Neuroendocrine" | Metastasis | 0.42 (0.28–0.65), q = 0.005 | 0.47 (0.30–0.74), n.s. | 4 vs 18 |
| L16 · Metallothionein | BCR | 0.66 (0.50–0.86), n.s. | 0.57 (0.41–0.78), q = 0.019 | 20 vs 36 |
| L16 · Metallothionein | Metastasis | 0.59 (0.38–0.91), n.s. | 0.65 (0.41–1.02), n.s. | 6 vs 16 |
| L12 · Cycling kinase | BCR | 1.15 (0.89–1.47), n.s. | 1.16 (0.89–1.51), n.s. | 32 vs 24 |
| L12 · Cycling kinase | Metastasis | 1.14 (0.76–1.71), n.s. | 1.19 (0.79–1.79), n.s. | 13 vs 9 |

HR < 1: a higher score goes with lower risk. "Events, high vs low score" splits the 248 patients at
the median module score (124 vs 124). n.s. = not significant (q >= 0.05).

### How these numbers relate to other results

| Where | Belfast endpoint | Agrees? |
|---|---|---|
| 8-cohort PCA results (`docs/pca_main_cohorts.md`) | BCR | Yes: the BCR rows above are identical |
| 11/30 deck, slide 23 (Belfast, earlier Nov 15 build) | Metastasis | Nearly: L58 0.39 → 0.38, L60 0.43 → 0.42; L12 events 12 vs 10 → 13 vs 9 |
| Patrick's Decipher comparison | Metastasis → BCR | His Decipher HR drops from 1.58 (p = 0.016) to 1.23 (p = 0.10) on BCR; same direction of change as here |

## Method

For each endpoint and each scored module (`src/ds_bu_bioinformatics/endpoint_comparison.py`):

1. Take eligible patients for that endpoint (`<endpoint>_eligible`, with known time and event).
2. **Unadjusted:** Cox model of the endpoint on the module score, using `module_scores.survival`.
3. **Adjusted:** the same model plus the cohort's clinical covariates from
   `module_analysis.COVARIATES` (Belfast: age, Gleason 8+, clinical T3+), on complete cases.
4. **Multiple testing:** Benjamini–Hochberg q-values across all scored modules, separately for each
   endpoint and model (`module_analysis.bh`).
5. **Events by score group:** patients split at the median score; events counted in each half.

The module reuses the repo's existing Cox, covariate and FDR functions, so its numbers match
`module_scores` and `module_analysis`. It works for any cohort with more than one endpoint
(for example TCGA: `--endpoint pfi --endpoint os`).

## Reproduce

```
python -m ds_bu_bioinformatics.endpoint_comparison --scores data/analysis/pca_main8/belfast-v1_scores.csv --processed data/full-validation/processed/belfast-v1 --endpoint bcr --endpoint metastasis --module L58 --module L60 --module L16 --module L12 --output-dir data/analysis/belfast_endpoints
```

Outputs (in `--output-dir`; `data/` is gitignored):

| File | Contents |
|---|---|
| `comparison.csv` | One row per endpoint × module: HR, CI, p, q, C-index, adjusted HR, events by score group |
| `summary.md` | The tables above |
| `km.png` | Kaplan–Meier curves, high vs low score, one row per endpoint, one column per `--module` |

Tests: `python -m unittest discover -s tests -p "test_endpoint*.py"`.
