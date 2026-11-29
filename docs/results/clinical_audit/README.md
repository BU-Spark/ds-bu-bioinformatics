# Clinical outcome audit: what is missing, and what was recovered

**Checked November 29, 2026.** Missing outcomes in an export do not establish that the study lacks clinical data.

The original exports contained some outcome labels in **15/20 studies**. After exact-linked recovery, **16/20 studies** have outcome labels. Nakagawa still has no eligible GSVA modules, so outcome testing now covers 15 studies. Klein has both missing outcome labels and inadequate module coverage.

## Recovered from a primary-author repository

- **CPC-GENE:** exact CPCG identifiers match 208/213 expression patients. Added BCR (47 events) and metastatic relapse (17 events), with individual durations. The other five remain missing. Source BCR times are months; metastatic-relapse times are years and are multiplied by 12.
- **DKFZ:** exact patient identifiers match 82/95 expression patients. All 82 event labels and numeric durations agree with the original exported source fields. Author figure code confirms months; 18 BCR events now have usable time-to-event records. The other 13 remain missing.

Sources: [Fraser et al., 2021](https://doi.org/10.1038/s41467-021-26489-0), [pinned author data and code](https://github.com/mfraser3/ZNRF3_2021/tree/1eacd557f6b032c73137f556ad9f67dac6d9958b). The authors report 208 CPCG tumors with matched RNA and clinical outcome data. The downloaded supplementary availability matrix alone does not contain clinical event records; recovery uses the actual author RDS data. Figure 3 code documents CPCG duration units; Figure S8 code documents DKFZ units.

CPC-GENE and DKFZ use exploratory ordinary Cox analyses in the recovered clinical snapshot after reviewing their published primary-treatment cohort designs. This permission applies to the matched source subsets only and does not lift case-control/case-cohort restrictions in other studies. Original clinical exports and GSVA scores are unchanged; recovery produces a separate clinical-only snapshot.

## Still unresolved: no individual linked outcome labels

| Study | Evidence checked | Actual blocker |
|---|---|---|
| CancerMap | GEO GSE94767 and [DESNT paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC5669460/); the paper explicitly supplies CancerMap clinical information in its supplements | The required clinical workbook is identified, but retrieval returned publisher 403 / PMC browser challenges in this session. No sample-linked table was recovered. This is a retrieval/linkage blocker, not evidence that outcomes do not exist. |
| Den | GEO GSE72291 sample metadata and [primary RT study](https://pubmed.ncbi.nlm.nih.gov/25667284/), plus published reuse | The loaded GEO fields contain age, Gleason, stage and PSA, not individual BCR/metastasis labels. A verified patient-level clinical file/crosswalk was not found in the checked sources. Published totals cannot be assigned to patients. |
| Karnes | GEO GSE62116 and its original study description | GEO documents a case-cohort sample with metastasis outcomes, but those individual labels are absent from our deposited sample metadata. No verified public patient-level file/crosswalk was recovered. Ordinary Cox would additionally require a method accounting for case-cohort sampling. |
| Klein | GEO GSE62667 source metadata and DESNT reuse | No linked event file recovered; also zero eligible modules on the restricted deposited expression panel. Clinical recovery alone would not enable this GSVA comparison. |

No authors were contacted. A request to study authors would need the exact sample identifiers and endpoint definitions, not just aggregate event totals. Search/retrieval failures do not prove data are unavailable elsewhere.

## Other limited cohorts

- **Sun, Moscow:** event labels exist; the current source exports do not supply verified individual survival durations.
- **Erho:** metastatic-event labels exist; ordinary unweighted Cox is restricted by nested case-control sampling and no verified individual times are linked.
- **CPGEA:** BCR and bone-metastasis labels exist. The field “Month to surgery/BCR” does not establish a common event/censoring duration for all patients; status-only screening is retained.
- **Nakagawa:** PCSM labels and follow-up-related source fields exist. The current panel cannot score the modules, and the outcome-selected design also limits ordinary Cox.
- **Belfast:** complete event/time fields exist; timing/design review remains a separate restriction, so this screen retains status-only analysis.
- **Sboner:** event/time fields exist; outcome-selected sampling means the analysis remains status-only.
- Missing clinical values in CIT, Long, Stockholm and TCGA affect subsets/endpoints; they do not mean the entire study lacks outcomes.

## Every annotated endpoint

“Complete time” means a positive individual duration plus a known event/censoring label. It does not by itself authorize ordinary Cox.

| Study / endpoint | Profiles | Known labels before → after | Events after | Complete time before → after | Modules scored |
|---|---:|---:|---:|---:|---:|
| belfast-v1 / BCR | 248 | 248 → 248 | 56 | 248 → 248 | 130 |
| belfast-v1 / METASTASIS | 248 | 248 → 248 | 22 | 248 → 248 | 130 |
| cambridge-v2 / BCR | 112 | 112 → 112 | 19 | 112 → 112 | 133 |
| cancermap-v1 / BCR | 134 | 0 → 0 | 0 | 0 → 0 | 119 |
| cit-fullsource-v1 / BCR | 99 | 79 → 79 | 13 | 75 → 75 | 136 |
| cpc-gene-v1 / BCR | 213 | 0 → 208 | 47 | 0 → 208 | 136 |
| cpc-gene-v1 / METASTASIS | 213 | 0 → 208 | 17 | 0 → 208 | 136 |
| cpgea-public-v1 / BCR | 134 | 122 → 122 | 37 | 0 → 0 | 132 |
| cpgea-public-v1 / BONE_METASTASIS | 134 | 134 → 134 | 6 | 0 → 0 | 132 |
| den-v1 / METASTASIS | 139 | 0 → 0 | 0 | 0 → 0 | 126 |
| den-v1 / BCR | 139 | 0 → 0 | 0 | 0 → 0 | 126 |
| dkfz-eopc-public-recovery-v1 / BCR | 95 | 82 → 82 | 18 | 0 → 82 | 124 |
| erho-v1 / METASTASIS | 545 | 545 → 545 | 212 | 0 → 0 | 126 |
| karnes-v1 / METASTASIS | 235 | 0 → 0 | 0 | 0 → 0 | 126 |
| klein-v1 / METASTASIS | 182 | 0 → 0 | 0 | 0 → 0 | 0 |
| long-v1 / BCR | 100 | 100 → 100 | 49 | 91 → 91 | 136 |
| mortensen-v1 / BCR | 36 | 36 → 36 | 22 | 36 → 36 | 135 |
| moscow-v1 / BCR | 136 | 105 → 105 | 23 | 0 → 0 | 136 |
| nakagawa-v1 / PCSM | 596 | 596 → 596 | 103 | 0 → 0 | 0 |
| sboner-v2 / PCSM | 281 | 281 → 281 | 165 | 281 → 281 | 33 |
| sboner-v2 / OS | 281 | 281 → 281 | 206 | 281 → 281 | 33 |
| stockholm-v1 / BCR | 94 | 93 → 93 | 45 | 92 → 92 | 133 |
| sun-v1 / RECURRENCE | 79 | 79 → 79 | 39 | 0 → 0 | 126 |
| taylor-v2 / DFS | 131 | 131 → 131 | 27 | 131 → 131 | 135 |
| tcga-prad-v2 / PFI | 484 | 484 → 484 | 91 | 484 → 484 | 134 |
| tcga-prad-v2 / OS | 484 | 484 → 484 | 10 | 484 → 484 | 134 |
| tcga-prad-v2 / DSS | 484 | 482 → 482 | 5 | 482 → 482 | 134 |
| tcga-prad-v2 / DFI | 484 | 330 → 330 | 30 | 330 → 330 | 134 |

[Current association results and figures](../gsva_outcomes/README.md) · [Machine-readable audit](clinical_availability.csv) · [Input provenance](audit_manifest.json)
