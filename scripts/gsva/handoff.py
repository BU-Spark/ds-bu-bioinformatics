"""Verify an outcome screen and export endpoint summaries and a portable bundle."""
import argparse
import json
from pathlib import Path
import zipfile

import numpy as np
import pandas as pd

from annotated_outcomes import screen_flags
from outcomes import digest


def build(out):
    manifest = json.loads((out / 'manifest.json').read_text())
    for name, expected in manifest['input_sha256'].items():
        if digest(Path(name)) != expected:
            raise ValueError(f'Changed screen input: {name}')
    results = pd.read_csv(out / 'all_associations.csv')
    audit = pd.read_csv(out / 'endpoint_audit.csv').fillna('')
    keys = ['snapshot', 'endpoint', 'module']
    if results.duplicated(keys).any() or audit.duplicated(keys[:2]).any():
        raise ValueError('Duplicate results or endpoints')
    if not set(map(tuple, results[keys[:2]].to_numpy())).issubset(
            set(map(tuple, audit[keys[:2]].to_numpy()))):
        raise ValueError('Results contain an unaudited endpoint')
    recomputed = screen_flags(results.copy())
    for column in ['q_within_endpoint', 'q_across_method', 'passes_effect_threshold',
                   'effect_and_fdr', 'survival_model_candidate']:
        if not np.allclose(results[column], recomputed[column], equal_nan=True):
            raise ValueError(f'Incorrect saved selection: {column}')
    subsets = {'threshold_hits.csv': 'passes_effect_threshold',
               'evidence_hits.csv': 'effect_and_fdr',
               'survival_candidates.csv': 'survival_model_candidate'}
    for filename, flag in subsets.items():
        pd.testing.assert_frame_equal(pd.read_csv(out / filename),
                                      results.loc[results[flag]].reset_index(drop=True), check_dtype=False)
    rows = []
    for record in audit.to_dict('records'):
        group = results.loc[(results.snapshot == record['snapshot']) &
                            (results.endpoint == record['endpoint'])]
        if len(group) and ((group.events != record['analysis_events']).any() or
                           (group.other != record['analysis_other']).any()):
            raise ValueError('Analysis sample counts disagree with endpoint audit')
        entry = dict(record, tested=len(group))
        for label, flag in [('threshold', 'passes_effect_threshold'),
                            ('evidence', 'effect_and_fdr'),
                            ('survival', 'survival_model_candidate')]:
            selected = group.loc[group[flag]]
            entry[label + '_count'] = len(selected)
            entry[label + '_modules'] = '; '.join(
                f'{r.module} ({r.effect:+.3f})' for r in selected.itertuples())
        entry['absolute_effect_ge_0_8_count'] = int(group.effect.abs().ge(.8).sum())
        rows.append(entry)
    summary = pd.DataFrame(rows)
    summary.to_csv(out / 'endpoint_summary.csv', index=False)
    strict = results.loc[results.effect.abs().ge(.8)]
    strict.to_csv(out / 'effect_ge_0_8.csv', index=False)
    verification = {'status': 'passed', 'handoff_script_sha256': digest(Path(__file__)),
                    'tests': len(results), 'studies': len(audit.snapshot.unique()),
                    'endpoints': len(audit), 'evidence_associations': int(results.effect_and_fdr.sum()),
                    'survival_associations': int(results.survival_model_candidate.sum()),
                    'distinct_survival_modules': results.loc[results.survival_model_candidate, 'module'].nunique(),
                    'absolute_effect_ge_0_8': len(strict),
                    'screened_training_rows_only': manifest['screened_training_rows_only']}
    (out / 'verification.json').write_text(json.dumps(verification, indent=2) + '\n')
    files = sorted(p for p in out.iterdir() if p.suffix in {'.csv', '.json', '.md'})
    (out / 'checksums.sha256').write_text(''.join(f'{digest(p)}  {p.name}\n' for p in files))
    with zipfile.ZipFile(out / 'mansur-outcome-handoff.zip', 'w', zipfile.ZIP_DEFLATED) as bundle:
        for path in files + [out / 'checksums.sha256']:
            bundle.write(path, arcname=path.name)
    print(json.dumps(verification, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    build(parser.parse_args().out)


if __name__ == '__main__':
    main()
