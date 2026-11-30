# Download the computed GSVA scores

**[Download all GSVA score files — ZIP, 4.45 MB](gsva-scores-all-cohorts.zip?raw=true)**

These are the already computed score matrices. You do not need to rerun GSVA.

- **18 scored cohorts, 3,295 profiles:** the `scores/` directory inside the ZIP.
- **Klein and Nakagawa, 778 profiles:** supplied separately in `unscored_NA_only/` for completeness. All module scores in these two files are missing because of insufficient gene coverage; do not use them as scored data.
- Each CSV has samples as rows, `sample_id` as the first column, and 166 module columns (`L1`–`L166`). Blank values mean an ineligible module, not zero activity.
- The ZIP includes module annotations, per-cohort module coverage, a cohort summary, provenance, checksums and usage notes. [File index](file_index.csv) lists the paths **inside the archive** and the number of scored modules in each cohort.

Scores are exact copies from the validated `camplab-gsva-v3` run. Clinical outcome recovery did not change them. All archive members were checked against their checksums, and each score matrix was verified against the original run, sample/module dimensions and eligibility.

```python
import pandas as pd

scores = pd.read_csv(
    "gsva-scores-all-cohorts/scores/tcga-prad-v2_gsva_scores.csv",
    index_col="sample_id",
)
```

Keep sample identifiers unchanged when joining clinical data. Absolute GSVA scores depend on cohort composition and platform. For prediction on unseen patients, use a fold-aware or externally frozen scoring reference; these saved matrices were computed using each full cohort.

[Association results and figures](../gsva_outcomes/README.md) · [Clinical data availability](../clinical_audit/README.md)
