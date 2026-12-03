# Final report and lab handover

December 2, 2026. Summary for the team and Joshua Campbell’s lab.

## Findings

The project tests whether 166 atlas-derived gene modules associate with prostate cancer outcomes in bulk expression cohorts and improve prediction beyond clinical variables or existing signatures.

- **Processing:** 20 source variants contain 4,073 cohort profiles. These are not globally deduplicated patients. The [processing report](../full_source_validation.md) records checks, exclusions and source limitations.
- **GSVA:** 18 cohorts have scores for 3,295 profiles; 2,703 profiles across 15 cohorts enter outcome tests. Of 2,718 module–endpoint tests, 47 pass the effect and both FDR filters: 26 survival and 21 recorded-status associations. Additional survival rules leave 25 candidates across 19 modules. TCGA supplies 19 of those candidates across overlapping endpoints. No tested metastasis or mortality endpoint passes the combined filters. See [results and figures](../results/gsva_outcomes/README.md).
- **PCA and pooled Cox:** the [merged analysis guide](../pooled_and_decipher.md) reports 54/136 modules passing FDR across five cohorts, 15 after Gleason adjustment, and L12/L11 after Gleason plus stage adjustment. These are separate analyses from GSVA. The Decipher-like comparator is a gene-set score, not the commercial score; its reported C-indices are in-sample.
- **Prediction:** [PR #16](https://github.com/BU-Spark/ds-bu-bioinformatics/pull/16) contains prediction code and author-reported results. It was open when reviewed. Check its evaluation design and outputs before adopting its conclusions.

## Methods and processing

Each cohort pipeline acquires expression, annotations and clinical data; selects one tumor profile per source patient; joins exact identifiers; and records exclusions. Missing outcomes remain missing. Preserve original feature IDs and measurements rather than averaging probes solely because they share a symbol.

Exports contain expression, gene annotations, samples, clinical records, audits and provenance. CSV expression is features × samples; AnnData is samples × features, with clinical data in `obs` and annotations in `var`. See the [pipeline map](../pipeline_coverage.md) and [data dictionary](../data_dictionary.md).

GSVA runs independently within cohort using GSEApy 1.3.0, Gaussian scoring and the retained variable-gene background. Modules require five measured variable genes and 50% of original membership; otherwise scores remain NA. This is module coverage, not patient exclusion. Feature selection and expression transforms are source-specific; see [GSVA methods](../../scripts/gsva/README.md).

Permitted survival endpoints use univariable Cox with an absolute signed-concordance floor of 0.20. Status comparisons use Mann–Whitney with an absolute rank-biserial floor of 0.30. Both require BH q≤0.05 within study/endpoint and across tests of the same method. Survival shortlisting additionally requires ten events, ten censored records and a completed PH test with p≥0.05.

PCA standardizes genes within cohort, calculates PC1, orients higher scores toward higher module expression and scales to SD 1. Its scoring rules differ from GSVA; retain the separate [PCA](../module_scoring.md) and [module-analysis](../module_analysis.md) methods.

Keep study-specific endpoints and treatment settings distinct. Complete time fields alone do not justify ordinary Cox in outcome-selected samples. The [clinical audit](../results/clinical_audit/README.md) documents recovered CPC-GENE/DKFZ outcomes and restrictions. Review cross-study overlap before claiming independent validation.

## Files and reproduction

Start with the [repository README](../../README.md), run `uv sync --locked`, then follow the [rebuild guide](../rebuilding.md) for the cohort. Use fresh output directories. CIT requires its pinned R environment; DKFZ and CPGEA use documented public processed variants.

The [score archive](../results/gsva_scores/README.md) provides computed GSVA matrices, coverage and checksums. The [outcome results](../results/gsva_outcomes/README.md) provide all tests, selected associations, audits, figures and manifests. Follow the existing [GSVA handoff](../gsva_outcome_handoff.md) for downstream commands.

Full reproduction requires research inputs excluded from Git: processed/raw snapshots, recovered clinical data, the client workbook and frozen module membership. In the original workspace these are under `data/full-validation-all/`, `data/analysis/clinical-recovery-v2/`, `data/raw/modules/` and `data/analysis/preserved-pca-gsva-source/modules/`. Transfer exact inputs with their existing checksums and environments; a fresh clone alone is insufficient.

## Remaining work

- Patrick/Vijay: transfer complete PCA scores, historical model inputs and fit tables; reconcile model-specific cohort/sample counts. Their implementations are already merged.
- William: complete prediction review and transfer splits, evaluation tables and uncertainty, checking preprocessing and selection against held-out patients.
- Josh/Patrick/Vijay: clarify L60’s “Neuroendocrine” annotation; retain the source label until resolved.
- Team: verify patient overlap and lab access to research inputs. Tareq/Deep/Justin should confirm the report format, deadline and handover destination.

The final report should cover the scientific question, cohort selection, processing, scoring, outcome findings, prediction evaluation, limitations and reproduction. Original sources are the [meeting notes](https://drive.google.com/drive/u/1/folders/1BwNOSB1NMc4IA88DJsMp_vehcoYVv0UA), [presentations](https://drive.google.com/drive/u/1/folders/1MxlXEfP0Bl-N2ItQiGnpxCrzZIs1QdUa) and linked repository reports.
