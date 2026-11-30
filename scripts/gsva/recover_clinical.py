"""Recover exact-linked CPC-GENE and DKFZ outcomes from the authors' public data.

Writes a separate clinical-only analysis snapshot; original exports stay intact.
Install the optional reader with `uv pip install rdata==1.1.0`.
"""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import urllib.request
import warnings

import numpy as np
import pandas as pd

COMMIT = '1eacd557f6b032c73137f556ad9f67dac6d9958b'
BASE = f'https://raw.githubusercontent.com/mfraser3/ZNRF3_2021/{COMMIT}/'
PAPER = 'https://doi.org/10.1038/s41467-021-26489-0'
FILES = {
    'CPCGENE.OUTCOME.ADJUSTED.PGA.rds': '98383befe6f6be94a137ce52a43db5579f32f9a5d83df963a47ae57883563ec5',
    'DKFZ.ZNRF3.RNA.Outcome.rds': '436fd128df00cebb0d4be1a46faad0a08ab0ec5d0d466f9a5f60fb5221e32d5b',
    'Fraser_et_al_Figure3.R': 'd0ea9bd40bbf0dc51d0df27d35ca9e98e79c6bd6cf201db85b587b04938909a1',
    'Fraser_et_al_FigureS08.R': 'c5b42a45aa9a179e5ad75137c6ea8723a468ea12c55a9ea49a02d3ac4fd5fadd',
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def link(clinical, source, *, key, event, time, endpoint, unit):
    """Exact patient join, explicit units, and no overwrite of conflicting facts."""
    if unit not in {'months', 'years'}:
        raise ValueError('Unknown time unit')
    if (not clinical.sample_id.is_unique or not clinical.patient_id.is_unique
            or clinical.patient_id.isna().any() or not source[key].is_unique
            or source[key].isna().any()):
        raise ValueError('Missing or duplicate patient identifiers')
    table = source.set_index(key)
    selected = table.reindex(clinical.patient_id)
    known = clinical.patient_id.isin(table.index).to_numpy()
    status = pd.to_numeric(selected[event], errors='raise').to_numpy(dtype=float, na_value=np.nan)
    months = pd.to_numeric(selected[time], errors='raise').to_numpy(dtype=float, na_value=np.nan)
    months = months * (12 if unit == 'years' else 1)
    if (not np.isin(status[known], [0, 1]).all() or not np.isfinite(months[known]).all()
            or (months[known] <= 0).any()):
        raise ValueError('Invalid source outcome or duration')
    result = clinical.copy()
    for field, values in [('event', status), ('months', months)]:
        column = f'{endpoint}_{field}'
        previous = (pd.to_numeric(result[column], errors='raise').to_numpy(dtype=float, na_value=np.nan, copy=True)
                    if column in result else np.full(len(result), np.nan))
        overlap = known & np.isfinite(previous)
        if not np.allclose(previous[overlap], values[overlap], rtol=0, atol=1e-8):
            raise ValueError(f'Source conflicts with existing {column}')
        previous[known] = values[known]
        result[column] = pd.array(previous, dtype='Int8' if field == 'event' else 'Float64')
    result[f'{endpoint}_eligible'] = result[f'{endpoint}_event'].notna() & result[f'{endpoint}_months'].gt(0).fillna(False)
    result[f'{endpoint}_time_unit'] = 'months'
    result[f'{endpoint}_eligibility_reason'] = np.where(result[f'{endpoint}_eligible'], 'eligible', 'missing_status')
    result[f'{endpoint}_clinical_source'] = result.get(f'{endpoint}_clinical_source', 'unavailable')
    result.loc[known, f'{endpoint}_clinical_source'] = PAPER + ' ; author repository at ' + COMMIT
    result[f'linked__{endpoint}_present'] = known
    audit = result[['sample_id', 'patient_id']].copy()
    audit['endpoint'] = endpoint
    audit['matched'] = known
    audit['source_time_unit'] = unit
    audit['months_per_source_unit'] = 12 if unit == 'years' else 1
    return result, audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--clinical', type=Path, default=Path('data/full-validation-all/processed'))
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--cache', type=Path, default=Path('data/raw/clinical-recovery-fraser-2021'))
    args = parser.parse_args()
    if args.out.exists():
        parser.error('--out must be fresh')
    import rdata
    args.cache.mkdir(parents=True, exist_ok=True)
    for name, expected in FILES.items():
        path = args.cache / name
        if not path.exists():
            path.write_bytes(urllib.request.urlopen(BASE + name, timeout=40).read())
        if sha(path) != expected:
            raise ValueError(f'Source checksum mismatch: {name}')
    inputs = {str(Path(__file__)): sha(Path(__file__))}
    for folder in sorted(args.clinical.iterdir()):
        if (folder / 'clinical.csv').exists():
            dest = args.out / 'processed' / folder.name
            dest.mkdir(parents=True)
            for name in ['clinical.csv', 'metadata.json']:
                path = folder / name
                inputs[str(path)] = sha(path)
                shutil.copy2(path, dest / name)
    def read(name):
        with warnings.catch_warnings():
            # rdata converts tibble subclasses through their data.frame base.
            warnings.filterwarnings('ignore', message='Missing constructor for R class')
            return rdata.read_rds(args.cache / name)
    specs = {
        'cpc-gene-v1': ('CPCGENE.OUTCOME.ADJUSTED.PGA.rds', 'cpcg.id',
                        [('bcr', 'bcr.bin', 'bcr.time', 'months'),
                         ('metastasis', 'mets.bin', 'mets.time', 'years')]),
        'dkfz-eopc-public-recovery-v1': ('DKFZ.ZNRF3.RNA.Outcome.rds', 'dkfz.id',
                                         [('bcr', 'bcr', 'time', 'months')]),
    }
    summaries = []
    for snapshot, (filename, key, endpoints) in specs.items():
        folder = args.out / 'processed' / snapshot
        clinical = pd.read_csv(folder / 'clinical.csv', dtype={'sample_id': str, 'patient_id': str}, low_memory=False)
        metadata = json.loads((folder / 'metadata.json').read_text())
        source = read(filename)
        audits = []
        for endpoint, event, time, unit in endpoints:
            clinical, audit = link(clinical, source, key=key, event=event, time=time, endpoint=endpoint, unit=unit)
            audits.append(audit)
            metadata.setdefault('endpoints', {})[endpoint] = {
                'definition': 'Biochemical recurrence' if endpoint == 'bcr' else 'Clinical metastatic relapse',
                'unit': 'months', 'duration_available': True,
                'source_duration_unit': unit, 'time_origin': 'Definitive treatment (radical prostatectomy in matched records)',
                'censoring': 'Source event-free follow-up; preserve authors endpoint-specific observed durations',
                'source': BASE + filename, 'source_sha256': FILES[filename],
                'units_evidence': BASE + ('Fraser_et_al_Figure3.R' if snapshot == 'cpc-gene-v1' else 'Fraser_et_al_FigureS08.R'),
            }
            summaries.append({'snapshot': snapshot, 'endpoint': endpoint,
                              'profiles': len(clinical), 'matched': int(audit.matched.sum()),
                              'events': int(clinical[f'{endpoint}_event'].sum()),
                              'source_records_not_in_assay': int((~source[key].isin(clinical.patient_id)).sum()),
                              'original_source_unit': unit})
        metadata['analysis_policy'] = {
            'ordinary_cox_allowed': True, 'validation_status': 'Exact patient linkage and units verified against author data and figure code',
            'sampling_design': 'Published primary-treatment cohort; analysis limited to available expression/outcome subset',
            'reason': 'Exploratory within-cohort association; no outcome-selected case-control or case-cohort sampling declared for these cohorts',
            'patient_overlap': 'Cross-study overlap not established; do not pool as independent cohorts',
        }
        metadata['clinical_recovery'] = {'source_publication': PAPER, 'commit': COMMIT,
                                         'original_clinical_sha256': inputs[str(args.clinical / snapshot / 'clinical.csv')]}
        clinical.to_csv(folder / 'clinical.csv', index=False)
        pd.concat(audits).to_csv(folder / 'clinical_recovery_audit.csv', index=False)
        (folder / 'metadata.json').write_text(json.dumps(metadata, indent=2) + '\n')
    pd.DataFrame(summaries).to_csv(args.out / 'recovery_summary.csv', index=False)
    manifest = {'source_commit': COMMIT, 'paper': PAPER,
                'source_files': {BASE + name: digest for name, digest in FILES.items()},
                'input_sha256': inputs, 'reader': {'rdata': rdata.__version__},
                'outputs_sha256': {str(p.relative_to(args.out)): sha(p) for p in sorted(args.out.rglob('*')) if p.is_file()}}
    (args.out / 'recovery_manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print(pd.DataFrame(summaries).to_string(index=False))


if __name__ == '__main__':
    main()
