# Processed datasets for all 20 cohorts

This directory supplies the complete preserved dataset archive: **4,073 cohort profiles across 20 cohorts**, in processed CSV and AnnData formats, with a separate recovered clinical snapshot. The archive is 4,439,354,004 bytes (4.13 GiB). It contains 308 files plus an internal checksum manifest. This is a data handoff of existing exports, not a new processing or statistical-analysis run.

## Download and extract

The archive is split into three segments stored with **Git LFS**, so each object is below 2 GiB. All three are required. They reconstruct the original ZIP byte-for-byte; individual segments cannot be unzipped separately.

Install [Git LFS](https://git-lfs.com/) before downloading the data. From a checkout of this branch, run:

```sh
git lfs install
git lfs pull --include="fa26/data/processed-datasets/*.zip.part*"
python3 fa26/data/processed-datasets/reassemble.py
unzip fa26/data/processed-datasets/processed-datasets-all-20-cohorts.zip -d processed-datasets
```

On Windows, use Python 3 to run `reassemble.py`, then extract the resulting ZIP with an archive utility. The script verifies every segment's SHA-256 and the reconstructed ZIP's SHA-256. It refuses to overwrite an existing ZIP. GitHub's source-code ZIP may contain LFS pointers rather than the dataset bytes; use Git LFS to obtain the objects.

| File | Bytes | Purpose |
|---|---:|---|
| `processed-datasets-all-20-cohorts.zip.part001` | 1,610,612,736 | First segment |
| `processed-datasets-all-20-cohorts.zip.part002` | 1,610,612,736 | Second segment |
| `processed-datasets-all-20-cohorts.zip.part003` | 1,218,128,532 | Third segment |
| `dataset_archive_manifest.json` | Small | Exact file sizes and SHA-256 hashes |
| `SHA256SUMS` | Small | Segment checksums |
| `reassemble.py` | Small | Verification and ZIP reconstruction |

Original ZIP SHA-256: `9cfa5a9b7e84ebb3d11a14e8340819bc789aab9b3d029ab4b153f1ab1632420c`.

## Archive contents

- `processed/<snapshot>/`: expression CSVs, gene annotations, sample identifiers, original clinical records, mapping/sample audits, metadata, validation and checksums. CSV expression is features × samples.
- `anndata/<snapshot>/expression.h5ad`: the same expression export as samples × features, with sample/clinical fields in `obs`, gene/feature annotations in `var`, and associated metadata/checksums.
- `clinical-recovery/processed/<snapshot>/`: the separate clinical snapshot used for outcome testing, including recovered/verified CPC-GENE and DKFZ follow-up. Join by exact `sample_id`. Original clinical CSVs and AnnData `obs` were not overwritten with recovered records.
- `clinical-recovery/recovery_manifest.json`, `cohort_inventory.csv` and `documentation/`: provenance, inventory and eligibility documentation.
- `README.txt`, `archive_manifest.json`, `SHA256SUMS`: archive guidance, file inventory and internal file checksums.

Snapshots: Belfast, Cambridge, CancerMap, CIT, CPC-GENE, CPGEA, Den, DKFZ, Erho, Karnes, Klein, Long, Mortensen, Moscow, Nakagawa, Sboner, Stockholm, Sun, Taylor and TCGA. Exact snapshot identifiers are listed in `dataset_archive_manifest.json`'s reconstructed archive inventory and the ZIP's `cohort_inventory.csv`.

Read the internal README and metadata before analysis. Missing values, gene coverage, endpoint definitions, sampling restrictions and possible cross-study patient overlap remain limitations. The cohort counts are not globally deduplicated patient counts. These files do not establish that every profile is eligible for GSVA or outcome testing. Raw source caches, dependency environments and the client module workbook are not included; GSVA scores and model-result tables are separate deliverables. Provenance files can reference original workspace paths.

## Storage

The Git commit stores small LFS pointers; GitHub LFS stores the large objects. Download availability remains subject to the repository owner's LFS storage/bandwidth allowance. Do not commit the reconstructed ZIP or extracted dataset files as ordinary Git objects.
