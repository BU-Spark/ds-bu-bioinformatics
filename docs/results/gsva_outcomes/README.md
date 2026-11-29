# GSVA results: modules associated with each study’s outcomes

**For the November 30 team meeting · Mansur Orazkhan · exploratory discovery analysis**

We tested module activity against each study’s annotated clinical outcomes, rather than only comparing modules with one another. **47 module–outcome associations passed our effect-size and false-discovery filters.** **25 associations (19 distinct modules) also passed the stricter survival shortlist.** These are candidates for follow-up, not validated predictors.

| What was checked? | Result |
|---|---:|
| Studies audited | 20 |
| Profiles with computed GSVA scores | 3,295 across 18 cohorts |
| Profiles actually used in outcome tests | 2,703 across 15 cohorts |
| Annotated study–endpoint combinations | 28 |
| Combinations actually tested | 22 across 15 studies |
| Module–outcome tests | 2,718 |
| Passed effect-size threshold | 581 |
| Passed effect-size + both FDR filters | 47 |
| Survival shortlist | 25 associations / 19 modules |

**Clinical data update:** exact-linked author data recovered BCR and metastatic-relapse follow-up for **208/213 CPC-GENE patients** and confirmed BCR follow-up in months for **82/95 DKFZ patients**. The [20-study clinical audit](../clinical_audit/README.md) identifies the four studies still lacking linked outcome labels and explains which other studies have labels but limited survival analysis. CPC-GENE is now tested, with no associations passing both effect/FDR filters. DKFZ L60 passes the evidence filters but has a proportional-hazards flag and is excluded from the survival shortlist.

## 1. Where are the results?

![Every endpoint: module hits on the left, analyzed profiles and events on the right](figures/endpoint_overview_clinical_v2.png)

**Read this chart:** each bar counts module–outcome associations passing the effect and both FDR filters. Teal is the stricter survival subset; the lighter segment contains the other evidence hits. A tested endpoint with zero hits differs from an endpoint that could not be tested. **“15 hits / 134 modules” counts modules, not patients.** The columns on the right show the actual analyzed profiles and events/cases. For example, TCGA PFI uses **484 profiles and 91 events**. The overall profile count counts each sample once within its cohort across endpoints; it is not a count of verified unique patients across studies. See [the analyzed-profile counts by cohort](analysis_profiles_by_cohort.csv).

8 studies have qualifying associations. **19 of the 25 survival associations come from TCGA**, across PFI and DFI; those endpoints share patients. No tested metastasis or mortality endpoint passed the combined filters. Sparse events, missing labels and restricted designs limit what those negative screens mean.

**Why are some endpoints not tested?** CancerMap’s clinical workbook is identified but could not be retrieved because the publisher/PMC download routes returned access errors. Den and Karnes lack a verified individual-outcome table linked to our sample IDs in the sources checked. Klein lacks linked outcome labels and eligible module scores. Nakagawa has outcome labels but no eligible module scores on its targeted panel. These are specific data/linkage or gene-coverage limitations, not evidence that the studies never collected outcomes.

## 2. Which modules should the team inspect?

This table contains **all 47 evidence associations**. Arrows indicate the direction of association: ↑ higher scores in recorded cases or earlier events; ↓ lower scores in cases or later events. Directions describe associations and do not establish causal effects.

| Study | Endpoint | Method | Events / other | Evidence modules | Survival shortlist |
|---|---|---|---:|---|---:|
| Belfast | BCR | Recorded status | 56 / 192 | L16 ↓, L60 ↓ | 0 |
| CPGEA | BCR | Recorded status | 37 / 85 | L11 ↑, L12 ↑ | 0 |
| DKFZ | BCR | Survival | 18 / 64 | L60 ↓ | 0 |
| Moscow | BCR | Recorded status | 23 / 82 | L5 ↓, L12 ↑, L30 ↓, L86 ↓, L88 ↓, L96 ↓, L106 ↓, L107 ↓, L108 ↓, L109 ↓, L116 ↓, L120 ↓, L121 ↓, L125 ↓, L163 ↓, L164 ↓ | 0 |
| Stockholm | BCR | Survival | 45 / 47 | L59 ↓, L83 ↓, L110 ↓, L141 ↑, L149 ↑ | 5 |
| Sun | RECURRENCE | Recorded status | 39 / 40 | L5 ↓ | 0 |
| Taylor | DFS | Survival | 27 / 104 | L23 ↑ | 1 |
| TCGA | PFI | Survival | 91 / 393 | L11 ↑, L12 ↑, L16 ↓, L58 ↓, L59 ↓, L60 ↓, L61 ↓, L62 ↓, L63 ↓, L74 ↑, L78 ↓, L83 ↓, L110 ↓, L127 ↑, L147 ↑ | 15 |
| TCGA | DFI | Survival | 30 / 300 | L60 ↓, L121 ↓, L127 ↑, L147 ↑ | 4 |

For module names, effects, hazard ratios, confidence intervals and q-values, open [the 47-row evidence table](evidence_hits.csv). The [endpoint summary](endpoint_summary.csv) includes all 28 combinations, including the endpoints with zero hits or no available analysis.

## 3. How large are the survival associations?

![All survival-shortlist hazard ratios, with 95 percent confidence intervals, grouped by cohort and endpoint](figures/survival_forest.png)

**Read this plot:** each dot is a hazard ratio per one standard deviation higher module score. Bars show nominal 95% confidence intervals; 1 means no association. Blue is lower event hazard and red is higher event hazard. The estimates are unadjusted for clinical factors, selected in the discovery data, and the intervals are not corrected for selection.

Examples: TCGA DNA replication (L11) has PFI HR **1.78 (1.45–2.19)**; Stockholm androgen-independent proliferation (L149) has BCR HR **1.87 (1.36–2.57)**; Taylor nuclear transportation (L23) has DFS HR **2.21 (1.44–3.41)**. L60’s workbook label “Neuroendocrine” remains unresolved; do not interpret its inverse association as a protective biological mechanism.

## 4. Do the directions agree across cohorts?

![Signed concordance of shortlisted modules across survival cohorts, with evidence hits marked](figures/cross_cohort_direction.png)

**Read this heatmap:** blue means higher scores rank later events; red means earlier events. A dot marks an effect-plus-FDR hit. Unmarked cells are still shown so the figure does not hide weak or inconsistent results. Gray NA means the module was not scored. This view uses one recurrence/progression endpoint per survival cohort; the overview and CSVs retain all other endpoints.

**Encouraging:** L59 (AR), L83 (EMT) and L110 (PI3K) qualify for the survival shortlist in both Stockholm and TCGA with matching directions. **Limit:** endpoints differ, studies may overlap, and all cohorts participated in discovery. This is not a held-out replication test.

## 5. What counts as a hit?

| Analysis | Effect floor | Additional evidence requirement |
|---|---|---|
| Time-to-event | Absolute signed concordance ≥ 0.20 (direction-oriented C ≥ 0.60) | Cox p-values: BH q ≤ 0.05 within endpoint and across survival tests |
| Recorded case/noncase status | Absolute rank-biserial correlation ≥ 0.30 (direction-oriented ordering probability ≥ 0.65) | Mann–Whitney p-values: BH q ≤ 0.05 within endpoint and across status tests |
| Survival shortlist | Pass survival evidence filters | ≥10 events, ≥10 censored records, completed PH test with p ≥ 0.05 |

The two FDR screens are not independent confirmations. A nonsignificant proportional-hazards test does not prove the assumption. Status-only analyses cannot account for differing follow-up and do not estimate time-specific future risk.

**Why not use 0.8?** The meeting suggested a strong-correlation cutoff. These endpoint-specific effects are not Pearson correlations. Applying |effect| ≥ 0.8 yields only TCGA DSS L18 and L119, both based on five deaths; neither passes FDR or the survival shortlist. See [the strict-cutoff audit](effect_ge_0_8.csv). The moderate thresholds are documented exploratory choices, not established clinical cutoffs.

## 6. What can William and Patrick use?

- **Patrick:** use the [survival shortlist](survival_candidates.csv) and full confidence intervals for endpoint-specific review. Check clinical adjustment and endpoint definitions before making prognostic claims.
- **William:** use these results to define discovery hypotheses. Repeat feature selection inside training folds, compare clinical-only versus clinical-plus-module models, and validate on unseen patients. Saved cohort-wide GSVA scores also need a fold-aware or frozen reference for inductive prediction.
- **Team:** confirm the eight priority cohorts and check overlapping patients before designating a primary validation set. The current analysis covers all available endpoints without pooling cohorts.

**Evidence status:** useful exploratory associations; independent prognostic value, improved prediction and clinical usefulness are not established.

## Definitions

| Label | Meaning |
|---|---|
| BCR | Biochemical recurrence |
| DFS | Disease-free survival |
| PFI / DFI | Progression-free interval / disease-free interval |
| OS / DSS | Overall survival / disease-specific survival |
| PCSM | Prostate-cancer-specific mortality |
| HR / CI | Hazard ratio / confidence interval |
| FDR / BH | False discovery rate / Benjamini–Hochberg correction |

These labels do not replace study-specific definitions, time origins or coding. Check [the endpoint audit](endpoint_audit.csv) and each cohort’s metadata.

## Files and reproduction

- **[Download the computed GSVA score matrices](../gsva_scores/README.md)** — ready-to-use CSVs for all cohort exports; no GSVA rerun needed.
- [All 2,718 association tests](all_associations.csv), including unsuccessful screens.
- [581 effect-threshold hits](threshold_hits.csv), before requiring both FDR screens.
- [47 evidence associations](evidence_hits.csv) and [25 survival associations](survival_candidates.csv).
- [Verification](verification.json), [screen settings and source hashes](manifest.json), [scoring validation](scoring_validation.json) and [screen checksums](checksums.sha256).
- [Methods, team handoff and presentation notes](../../gsva_outcome_handoff.md).

Regenerate the figures and this page from the committed aggregate CSVs:

```sh
MPLCONFIGDIR=/tmp/dsbio-matplotlib .venv/bin/python scripts/gsva/present_results.py
```

The figure script requires pandas, NumPy and Matplotlib, already used by this project. Figures use aggregate results only. The separate score download supplies sample-level GSVA matrices; raw expression and clinical outcome records are not included. PNG files render on GitHub; SVG copies support poster or slide reuse. Presentation outputs have their own [checksum manifest](presentation_manifest.json), separate from the analysis checksums.
