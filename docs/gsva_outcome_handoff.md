# Mansur: module-to-outcome analysis and team handoff

Assignment source: [11/24 team meeting notes](https://docs.google.com/document/d/1uOhO9Mdi2Cd9M6ZVUIEZ0hbWmYhPl6cNpJW9UXahwjg/edit) and the supplied team task screenshot. Prepared for the November 30 meeting.

**Start here:** [Visual results for the team](results/gsva_outcomes/README.md), including every endpoint, all evidence module IDs, survival hazard ratios and a cross-cohort direction heatmap.

## Completed scope

- Test eligible CampLab modules separately against every available annotated outcome, beyond BCR, DFS and PFI.
- Audit all 20 cohorts and 28 study–endpoint combinations, including unavailable labels and unscorable panels.
- Integrate validation, outcome screening, endpoint summaries and packaging into a reproducible downstream pipeline.
- Supply aggregate results and a prediction handoff for William and Patrick, plus presentation talking points.

The current analysis includes recovered CPC-GENE and DKFZ follow-up. Four cohorts still lack verified linked outcome records; see the [clinical audit](results/clinical_audit/README.md). The shared meeting notes have not been edited. Patrick's broader Cox/forest-plot work and William's prediction-model experiments remain their assigned work. No final poster has been submitted.

## Results and where to find them

The updated screen performed 2,718 module–endpoint tests in 15 studies. There are 47 associations meeting both the effect threshold and the two FDR criteria. Twenty-five associations, representing 19 distinct modules, meet the additional survival shortlist rules. Nineteen survival associations arise from TCGA across two endpoints; they are not independent validations.

There are **3,295 profiles with computed GSVA scores** and **2,703 profiles actually used in outcome tests**. The latter counts each sample once per cohort across the tested endpoints; patients may overlap across studies. The bar chart counts qualifying modules, while its separate right-hand columns show analyzed profiles and events/cases. [Analyzed profiles by cohort](results/gsva_outcomes/analysis_profiles_by_cohort.csv).

The screen includes CPC-GENE BCR and metastatic relapse and DKFZ BCR time-to-event analysis. CPC-GENE has 208 matched patients, but neither endpoint passes both effect/FDR filters. DKFZ L60 passes evidence filters but fails the proportional-hazards shortlist filter. See the clinical audit for the specific remaining data and linkage limitations.

- [Every endpoint, including module IDs, signed effects and reasons for omissions](results/gsva_outcomes/endpoint_summary.csv)
- [All attempted association tests](results/gsva_outcomes/all_associations.csv)
- [Effect-threshold hits](results/gsva_outcomes/threshold_hits.csv)
- [Effect and FDR hits](results/gsva_outcomes/evidence_hits.csv)
- [Survival shortlist](results/gsva_outcomes/survival_candidates.csv)
- [Detailed results report](results/gsva_outcomes/report.md)
- [Strict 0.8 sensitivity results](results/gsva_outcomes/effect_ge_0_8.csv)
- [Verification record](results/gsva_outcomes/verification.json)

The eight cohorts with evidence hits are Belfast, CPGEA, DKFZ, Moscow, Stockholm, Sun, Taylor and TCGA; TCGA has two qualifying endpoints. Other tested endpoints have no effect-plus-FDR hits. The endpoint summary distinguishes negative screens from missing labels and inadequate gene coverage.

## Methods and threshold decision

Scores come from the frozen within-cohort GSEApy GSVA release. Modules require at least five measured variable genes and at least 50% membership coverage. Cohorts are analyzed separately; absolute scores are not pooled across platforms. Klein and Nakagawa have no eligible modules.

For valid time-to-event endpoints, use univariable Cox regression with scores standardized per analysis sample SD. Report HR, 95% CI, Cox p-value and signed concordance, 2C−1. Higher scores ranking earlier events give positive signed concordance. Require absolute signed concordance at least 0.20, equivalent to a direction-oriented concordance of at least 0.60. This is a ranking effect, not Pearson correlation. Ordinary correlation with observed follow-up is inappropriate because follow-up includes censoring.

For endpoints with recorded case/noncase labels but no suitable approved survival analysis, use two-sided Mann–Whitney tests and rank-biserial correlation. Require absolute rank-biserial correlation at least 0.30, equivalent to a direction-oriented ordering probability of at least 0.65. Label associations do not estimate future risk at a specified horizon.

Evidence hits must also meet BH q≤0.05 within the study/endpoint and across all tests of the same method. These are two correction families, not two independent confirmations. The survival shortlist additionally requires at least ten events and ten censored observations and a completed proportional-hazards test with p≥0.05. A nonsignificant PH test does not prove the assumption.

The meeting proposed a strong correlation cutoff such as 0.8, while the screenshot asks for a reasonable threshold. We explicitly audit absolute effect≥0.8 on the chosen endpoint-specific scales; this is not a Pearson-correlation analysis. Only TCGA DSS L18 and L119 exceed it. Both use five events, neither passes the evidence criteria, and neither qualifies for the survival shortlist. No recorded-status association reaches 0.8. The moderate discovery cutoffs are practical screening choices, not universal or validated clinical thresholds; they were not lowered to target a hit count in this run.

## Reproduce the pipeline

From the repository root, using existing prepared clinical and GSVA inputs. First install the optional reader and recover exact-linked author data into a fresh snapshot:

```sh
uv pip install --python .venv/bin/python -r scripts/gsva/requirements-clinical-recovery.txt
.venv/bin/python scripts/gsva/recover_clinical.py \
  --out data/analysis/clinical-recovery-new
MPLCONFIGDIR=/tmp/dsbio-matplotlib .venv/bin/python scripts/gsva/pipeline.py \
  --allow-readme-drift \
  --clinical data/analysis/clinical-recovery-new/processed \
  --scoring-data data/full-validation-all \
  --out data/analysis/camplab-gsva-annotated-outcomes-new
```

Use a fresh output directory. Optional `--gsva`, `--clinical`, `--scoring-data` and `--training-samples` select inputs. The checked-in report uses `data/analysis/clinical-recovery-v2/processed`; original clinical exports are unchanged. The new recovery script pins the author repository commit and file SHA-256 hashes and rejects duplicate identifiers, invalid durations and conflicts with existing facts. Generate scores first using [the scoring guide](../scripts/gsva/README.md). The current scoring validator targets the frozen 20-cohort release. It verifies output checksums, scientific input hashes, score dimensions, eligibility and sample matching before screening. The explicit README option permits only changes to `scripts/gsva/README.md`, recording old and current hashes in scoring validation; it does not permit changes to scoring code, expression, clinical records or module membership. This documentation mismatch existed before the new pipeline command was introduced.

The command reruns the outcome screen, independently recalculates selection flags and FDR values from saved tests, checks the exported subsets, and writes `endpoint_summary.csv`, `effect_ge_0_8.csv`, `verification.json`, checksums and `mansur-outcome-handoff.zip`. Verification checks consistency and provenance; it does not establish statistical validity or external replication. This run uses all patients for discovery.

Analysis dependencies are in the project environment; the scoring engine's additional requirements are in `scripts/gsva/requirements-gseapy.txt`. Tests: `.venv/bin/python -m unittest discover -s tests -v`.

## Prediction handoff for William

Use `all_associations.csv` for transparent discovery reporting and `evidence_hits.csv` to inspect label associations. Use `survival_candidates.csv` as a discovery shortlist, not as a feature list already validated for prediction. Positive effects mean higher scores in recorded cases or earlier events; negative effects mean the reverse. HRs are per SD and are available for survival analyses only.

Before model evaluation, specify the endpoint, time origin, prediction horizon and sampling design. Keep BCR, recurrence, DFS, PFI, DFI, OS, DSS, PCSM and bone-metastasis labels distinct. Use each cohort's metadata and the endpoint audit rather than inferring endpoint definitions from an acronym. The source's eight priority cohorts should be explicitly confirmed by the team before designating a primary evaluation set; no unverified eight-cohort list is imposed here.

Split patients before outcome-based feature selection and audit overlapping patients across studies. Re-run the association screen on each training partition using `--training-samples fold-train.csv` with columns `snapshot,sample_id`. This option restricts outcome screening; it does not refit GSVA. Cohort-wide GSVA uses a cohort expression reference, so inductive evaluation also needs a fold-aware or externally frozen scoring transform. A fresh independent cohort or a properly nested evaluation is needed after this full-data discovery screen.

Compare a clinical-only baseline with a clinical-plus-module model using available validated clinical factors, restrained model complexity, discrimination, calibration and uncertainty. Report whether modules add value beyond grade/stage and other relevant clinical information. Avoid interpreting status-only cohorts as survival validation. Patients lacking linked outcomes remain unavailable for supervised evaluation.

## Presentation material

Suggested title: “Linking CampLab module activity to study-specific prostate cancer outcomes.”

1. **Problem and background:** module-to-module heatmaps characterize expression relationships; the assignment requires direct links to clinical outcomes. We tested outcomes separately and retained explicit coverage and endpoint limitations.
2. **Process and decisions:** 166 modules, 20 audited cohorts; 18 cohorts have scores. Describe gene coverage filtering, within-cohort GSVA, survival versus label methods, practical effect cutoffs and FDR control. Show the strict 0.8 sensitivity result.
3. **Results:** 2,718 tests, 47 evidence associations, 25 survival associations across 19 modules. Lead examples: TCGA L11 DNA replication PFI HR 1.78 (1.45–2.19); Stockholm L149 androgen-independent proliferation BCR HR 1.87 (1.36–2.57); Taylor L23 nuclear transportation DFS HR 2.21 (1.44–3.41). All HRs are per SD and unadjusted.
4. **Interpretation:** selected modules merit follow-up; TCGA supplies most survival hits. L60's workbook annotation “Neuroendocrine” remains unresolved. No module passed effect/FDR screening for metastasis or mortality endpoints. Sparse events and sampling limitations prevent treating this as evidence of no biological association.
5. **Next phase:** verify independent replication and annotation, fit clinically adjusted models, evaluate added predictive value, and document cohort overlap. Coordinate endpoint-specific forest plots with Patrick and validation design with William. The present analysis establishes discovery associations, not a validated clinical model.

Poster checklist for the team: confirm the official format, authors, affiliations, client/data acknowledgments and submission channel; select one readable endpoint summary and a cohort-specific effect plot; include limitations and data provenance; prepare poster information and e-poster for December 2. Official poster specifications were not supplied, so compliance with them is not claimed.
