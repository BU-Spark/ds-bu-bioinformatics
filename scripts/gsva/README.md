# CampLab GSVA

Score the 166 client-supplied modules independently within each cohort. The
prespecified eligibility floor is **five measured variable genes and at least
50% of the original module**. Five retains small signatures while avoiding
single-gene or few-gene proxies. The relative floor requires that at least
half of larger modules be represented. These are exploratory QC thresholds.
Restricted-background cohorts can yield within-cohort scores that are flagged
for exclusion from broad comparisons.

Use exact, case-sensitive source gene symbols and the frozen pipeline annotations.
Require a one-to-one relationship between symbol and the cohort annotation ID
and record all exclusions. The score engine uses explicit gene IDs to avoid
implicit symbol conversion. These IDs are Ensembl for Belfast and Entrez elsewhere. RNA-seq rows with multiple source features per Entrez ID
are excluded because collapsed or remapped rows cannot safely be summed after
transformation and might not be disjoint. CPC-GENE should already be gene-level.
Other microarray rows can contain multiple measurements. Select a single finite
variable representative by highest deposited median intensity, breaking ties
by feature ID. Higher hybridization signal is a practical proxy for detectability
within a platform, with possible probe affinity bias. For the GPL5188 PSR exports,
exclude multiple or unknown transcript cluster assignments per gene and select a
single PSR from the remaining cluster. PSRs remain exon-level proxies. For
Nakagawa, prioritize GPL5858 when a gene is represented on both DASL panels and
select by median within the preferred panel. Cross-panel intensities are never
averaged. Audits retain the discarded feature IDs and mapping evidence.

- Moscow mRNA counts use log2(1 + CPM) with the full pre-annotation library
  totals recorded by the source pipeline.
- CPGEA TPM, DKFZ RPKM, and Long FPKM use log2(1 + x) without rescaling after
  feature filtering. CPGEA retains the secondary derivative's labels and
  RPKM/FPKM are not treated as counts.
- Sun's documented linear MAS5 signals use log2(1 + x).
- Taylor's deposited normalized signal is the primary analysis because the
  source does not establish the exported log scale. Repeat with log2(1 + x),
  holding the feature selection and background fixed, and with an alternative
  array representative chosen by the largest IQR on the deposited scale.
- Preserve the deposited scale elsewhere, including the source log2/RMA or
  logged TCGA exports and already normalized PSR and DASL signals.

Use dense Gaussian GSVA with a weight of 1, modified Kuiper scoring and the
entire retained variable gene background. Score ineligible modules as NA.
The full run uses the available GSEApy 1.3.0 Rust GSVA implementation.
The optional Bioconductor engine is pinned to GSVA 2.6.15 with R 4.6 and
Bioconductor 3.23. The current shell cannot download Bioconductor packages.
Use separate run paths for the two engines.

From the repository root:

```sh
MPLCONFIGDIR=/tmp/dsbio-matplotlib .venv/bin/python -u scripts/gsva/run.py --engine gseapy --out data/analysis/camplab-gsva-v3 > /tmp/dsbio-gsva-v3.log 2>&1
.venv/bin/python scripts/gsva/validate.py --out data/analysis/camplab-gsva-v3 --log /tmp/dsbio-gsva-v3.log
```

For an environment with the supported R and Bioconductor versions installed:

```sh
Rscript -e 'BiocManager::install("GSVA", version = "3.23", ask = FALSE)'
.venv/bin/python scripts/gsva/run.py --engine bioconductor --rscript Rscript --out data/analysis/camplab-gsva-bioc-v1
```

The runner records actual package versions and hashes. GSEApy and Bioconductor
outputs require independent verification before interpreting any differences.

## Screen every annotated clinical outcome

Run this after GSVA and its validation, with a fresh output directory:

```sh
.venv/bin/python scripts/gsva/annotated_outcomes.py \
  --gsva data/analysis/camplab-gsva-v3 \
  --clinical data/full-validation-all/processed \
  --out data/analysis/camplab-gsva-annotated-outcomes-v1
```

The screen audits all standardized outcome columns and CPGEA's
source-annotated bone-metastasis label. It uses eligible event/censoring
times where ordinary Cox analysis is permitted. Elsewhere it screens
recorded case/noncase labels when both groups are represented. Such
associations depend on follow-up and study sampling. Outcome-selected
Sboner and nested case-control Erho are label-only.

Effect-size floors are absolute signed concordance of 0.20 for survival
(`2C - 1`, with positive values indicating earlier events at higher scores)
and absolute rank-biserial correlation of 0.30 for recorded status.
The output includes BH q-values within the study and endpoint and across
tests of the same method. Both must be at most 0.05 for an evidence hit.
The survival shortlist also requires at least ten events and ten censored
records and no nominal module proportional-hazards flag. Fits with five
through nine records in either group are exploratory and flagged as sparse.

- `all_associations.csv` contains every attempted test.
- `threshold_hits.csv` contains results passing the effect threshold.
- `evidence_hits.csv` additionally requires both FDR criteria.
- `survival_candidates.csv` contains the narrower survival shortlist.
- `endpoint_audit.csv` explains omissions and limitations for all study endpoints.
- `report.md` summarizes the results. `manifest.json` contains settings and input hashes.

For model development, pass `--training-samples fold-train.csv` with columns
`snapshot,sample_id` and a new output directory for each training fold.
This prevents outcome-based feature selection on held-out records. GSVA
transforms also require a fold-aware or externally frozen reference for
inductive prediction. The supplied cohort-wide scores and full-data
screen are exploratory and should not be reused as a preselected feature
list when evaluating performance on these same patients.
