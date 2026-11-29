# CampLab GSVA annotated-outcome screen

Reviewed **20 studies and 28 annotated study–endpoint combinations**. Tested **2,718 module–endpoint pairs** across 15 studies, with 2,718 successful tests. **47** passed the effect and both FDR criteria. **25** met the survival shortlist rules.

Higher positive effects indicate higher scores in recorded cases or earlier events, depending on the method. Negative effects indicate the reverse direction. Each study is analyzed separately.

- Time-to-event: Cox p-value and signed concordance `2C - 1`. Screen at **|2C − 1| ≥ 0.20**. Positive values correspond to higher scores ranking earlier events.
- Recorded status: two-sided Mann–Whitney and rank-biserial correlation. Screen at **|r| ≥ 0.30**. Recorded non-events can reflect shorter follow-up or outcome-dependent sampling.
- Evidence flag: effect passes the threshold and BH q ≤ 0.05 both within the study/endpoint and across tests using the same method. Fewer than ten records in either outcome group is flagged as low support.

## Every annotated endpoint

| Study | Outcome | Analysis | Events / other in analysis | Tested | Effect threshold | Effect + FDR | Survival shortlist |
|---|---|---|---:|---:|---:|---:|---:|
| belfast-v1 | BCR | Recorded status | 56 / 192 | 130 | 2 | 2 | 0 |
| belfast-v1 | METASTASIS | Recorded status | 22 / 226 | 130 | 10 | 0 | 0 |
| cambridge-v2 | BCR | Time-to-event | 19 / 93 | 133 | 49 | 0 | 0 |
| cancermap-v1 | BCR | No linked outcome labels | — | 0 | 0 | 0 | 0 |
| cit-fullsource-v1 | BCR | Time-to-event | 13 / 62 | 136 | 44 | 0 | 0 |
| cpc-gene-v1 | BCR | Time-to-event | 47 / 161 | 136 | 10 | 0 | 0 |
| cpc-gene-v1 | METASTASIS | Time-to-event | 17 / 191 | 136 | 11 | 0 | 0 |
| cpgea-public-v1 | BCR | Recorded status | 37 / 85 | 132 | 5 | 2 | 0 |
| cpgea-public-v1 | BONE_METASTASIS | Recorded status | 6 / 128 | 132 | 22 | 0 | 0 |
| den-v1 | METASTASIS | No linked outcome labels | — | 0 | 0 | 0 | 0 |
| den-v1 | BCR | No linked outcome labels | — | 0 | 0 | 0 | 0 |
| dkfz-eopc-public-recovery-v1 | BCR | Time-to-event | 18 / 64 | 124 | 36 | 1 | 0 |
| erho-v1 | METASTASIS | Recorded status | 212 / 333 | 126 | 0 | 0 | 0 |
| karnes-v1 | METASTASIS | No linked outcome labels | — | 0 | 0 | 0 | 0 |
| klein-v1 | METASTASIS | No linked outcome labels | — | 0 | 0 | 0 | 0 |
| long-v1 | BCR | Time-to-event | 40 / 51 | 136 | 19 | 0 | 0 |
| mortensen-v1 | BCR | Time-to-event | 22 / 14 | 135 | 42 | 0 | 0 |
| moscow-v1 | BCR | Recorded status | 23 / 82 | 136 | 42 | 16 | 0 |
| nakagawa-v1 | PCSM | No scored modules | — | 0 | 0 | 0 | 0 |
| sboner-v2 | PCSM | Recorded status | 165 / 116 | 33 | 0 | 0 | 0 |
| sboner-v2 | OS | Recorded status | 206 / 75 | 33 | 0 | 0 | 0 |
| stockholm-v1 | BCR | Time-to-event | 45 / 47 | 133 | 30 | 5 | 5 |
| sun-v1 | RECURRENCE | Recorded status | 39 / 40 | 126 | 10 | 1 | 0 |
| taylor-v2 | DFS | Time-to-event | 27 / 104 | 135 | 23 | 1 | 1 |
| tcga-prad-v2 | PFI | Time-to-event | 91 / 393 | 134 | 21 | 15 | 15 |
| tcga-prad-v2 | OS | Time-to-event | 10 / 474 | 134 | 69 | 0 | 0 |
| tcga-prad-v2 | DSS | Time-to-event | 5 / 477 | 134 | 101 | 0 | 0 |
| tcga-prad-v2 | DFI | Time-to-event | 30 / 300 | 134 | 35 | 4 | 4 |

## Lead results by study and outcome

The table shows the strongest absolute effect per study and endpoint among modules that passed the effect and both FDR screens.

| Study | Outcome | Module | Annotation | Signed effect | Method-wide q |
|---|---|---|---|---:|---:|
| belfast-v1 | BCR | L60 | Neuroendocrine | -0.357 | 0.00651 |
| cpgea-public-v1 | BCR | L12 | Cycling kinase | +0.393 | 0.0195 |
| dkfz-eopc-public-recovery-v1 | BCR | L60 | Neuroendocrine | -0.571 | 0.0163 |
| moscow-v1 | BCR | L109 | Cancer stem cell phenotype | -0.567 | 0.00563 |
| stockholm-v1 | BCR | L149 | Androgen Independent proliferation | +0.358 | 0.0136 |
| sun-v1 | RECURRENCE | L5 | Stromal Remodelling | -0.505 | 0.00776 |
| taylor-v2 | DFS | L23 | Nuclear transportation | +0.351 | 0.0251 |
| tcga-prad-v2 | DFI | L147 | ECM | +0.446 | 0.00313 |
| tcga-prad-v2 | PFI | L60 | Neuroendocrine | -0.374 | 2.43e-05 |

## Prediction handoff

This run screens all available outcomes and is for discovery.
Re-run feature screening inside each training fold, or freeze hypotheses and evaluate in an independent cohort. The training-sample option restricts outcomes used here. A separate fold-aware or externally frozen scoring transform is needed for inductive prediction because the saved GSVA scores use a cohort-level expression reference.
The survival shortlist applies the evidence, sample-support and proportional-hazards filters. Recorded-status hits are study-specific label associations and require a target and sampling design that match the prediction task. The estimates are univariable. For disease-specific survival, deaths from other causes are handled as censored under the deposited endpoint coding. The result estimates a cause-specific hazard association.

L60 retains its workbook annotation, which remains unresolved. No cohorts are pooled.
