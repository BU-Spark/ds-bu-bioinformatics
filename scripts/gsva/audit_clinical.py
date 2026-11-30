"""Audit all annotated endpoints before/after recovery without exporting patients."""
import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd

from annotated_outcomes import endpoints
from outcomes import LEGACY, clinical_endpoint


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--before', type=Path, default=Path('data/full-validation-all/processed'))
    parser.add_argument('--after', type=Path, required=True)
    parser.add_argument('--gsva', type=Path, default=Path('data/analysis/camplab-gsva-v3'))
    parser.add_argument('--out', type=Path, default=Path('docs/results/clinical_audit'))
    parser.add_argument('--screen', type=Path, default=Path('docs/results/gsva_outcomes'))
    args = parser.parse_args()
    coverage = pd.read_csv(args.gsva / 'cohort_summary.csv').set_index('snapshot')
    rows, inputs, contribution = [], {}, []
    screen_path = args.screen / 'all_associations.csv'
    associations = pd.read_csv(screen_path)
    inputs[str(screen_path)] = hashlib.sha256(screen_path.read_bytes()).hexdigest()
    for path in sorted(args.after.glob('*/clinical.csv')):
        name = path.parent.name
        original_path = args.before / name / 'clinical.csv'
        original = pd.read_csv(original_path, low_memory=False)
        current = pd.read_csv(path, low_memory=False)
        pd.testing.assert_series_equal(original.sample_id, current.sample_id)
        tested = associations.loc[associations.snapshot.eq(name)]
        if not tested.empty:
            indexed = current.set_index('sample_id')
            event_columns = {e: v for e, col, v in endpoints(indexed, name)}
            used = set()
            for endpoint, group in tested.groupby('endpoint'):
                ids = (set(clinical_endpoint(indexed, endpoint).index)
                       if group.method.iloc[0] == 'time_to_event'
                       else set(event_columns[endpoint].dropna().index))
                if not group.n.eq(len(ids)).all():
                    raise ValueError(f'{name}/{endpoint}: analyzed-profile count differs from saved tests')
                used.update(ids)
            contribution.append({'snapshot': name, 'profiles_analyzed': len(used),
                                 'analyzed_endpoints': tested.endpoint.nunique()})
        for p in [original_path, path]:
            inputs[str(p)] = hashlib.sha256(p.read_bytes()).hexdigest()
        original_endpoints = {e: values for e, col, values in endpoints(original, name)}
        meta = json.loads(path.with_name('metadata.json').read_text())
        for endpoint, column, values in endpoints(current, name):
            before = original_endpoints.get(endpoint, pd.Series(dtype=float))
            status = int(values.notna().sum())
            score_count = int(coverage.loc[name, 'scored_modules'])
            rows.append({'snapshot': name, 'profiles': len(current), 'endpoint': endpoint,
                         'scored_modules': score_count, 'known_status_before': int(before.notna().sum()),
                         'known_status_after': status, 'events_after': int(values.sum()),
                         'complete_time_records_before': int(original.get(endpoint + '_eligible', pd.Series(dtype=bool)).sum()),
                         'complete_time_records_after': int(current.get(endpoint + '_eligible', pd.Series(dtype=bool)).sum()),
                         'ordinary_cox_allowed': bool(meta.get('analysis_policy', {}).get('ordinary_cox_allowed', name in LEGACY)),
                         'blocker': '; '.join(x for x in [
                             'No linked outcome labels in this snapshot' if not status else '',
                             'No scored modules' if not score_count else ''] if x)})
    result = pd.DataFrame(rows)
    args.out.mkdir(parents=True, exist_ok=True)
    result.to_csv(args.out / 'clinical_availability.csv', index=False)
    pd.DataFrame(contribution).to_csv(args.screen / 'analysis_profiles_by_cohort.csv', index=False)
    summary = {'studies': result.snapshot.nunique(), 'endpoints_after': len(result),
               'studies_with_any_status_before': int(result.groupby('snapshot').known_status_before.max().gt(0).sum()),
               'studies_with_any_status_after': int(result.groupby('snapshot').known_status_after.max().gt(0).sum()),
               'studies_with_no_status_after': result.groupby('snapshot').known_status_after.max().loc[lambda x: x.eq(0)].index.tolist(),
               'profiles_used_in_analysis': sum(row['profiles_analyzed'] for row in contribution),
               'input_sha256': inputs, 'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (args.out / 'audit_manifest.json').write_text(json.dumps(summary, indent=2) + '\n')
    lines = ['# Clinical outcome audit: what is missing, and what was recovered', '',
             '**Checked November 29, 2026.** Missing outcomes in an export do not establish that the study lacks clinical data.', '',
             f'**{summary["studies_with_any_status_after"]}/20 studies** have some linked outcome labels. '
             'Nakagawa still has no eligible GSVA modules, so outcome testing now covers 15 studies. '
             'Klein has both missing outcome labels and inadequate module coverage.', '',
             f'**{summary["profiles_used_in_analysis"]:,} cohort profiles contribute to the outcome tests.** '
             'This counts each sample once within its cohort across tested endpoints; cross-study patient overlap is not resolved. '
             'It is distinct from 3,295 profiles with computed GSVA scores and from the number of modules tested. '
             '[Analyzed profiles by cohort](../gsva_outcomes/analysis_profiles_by_cohort.csv).', '',
             '## Recovered from a primary-author repository', '',
             '- **CPC-GENE:** exact CPCG identifiers match 208/213 expression patients. Added BCR (47 events) and metastatic relapse (17 events), with individual durations. The other five remain missing. Source BCR times are months; metastatic-relapse times are years and are multiplied by 12.',
             '- **DKFZ:** exact patient identifiers match 82/95 expression patients. All 82 event labels and numeric durations agree with the original exported source fields. Author figure code confirms months; 18 BCR events now have usable time-to-event records. The other 13 remain missing.', '',
             'Sources: [Fraser et al., 2021](https://doi.org/10.1038/s41467-021-26489-0), '
             '[pinned author data and code](https://github.com/mfraser3/ZNRF3_2021/tree/1eacd557f6b032c73137f556ad9f67dac6d9958b). '
             'The authors report 208 CPCG tumors with matched RNA and clinical outcome data. '
             'The downloaded supplementary availability matrix alone does not contain clinical event records; recovery uses the actual author RDS data. '
             'Figure 3 code documents CPCG duration units; Figure S8 code documents DKFZ units.', '',
             'CPC-GENE and DKFZ use exploratory ordinary Cox analyses in the recovered clinical snapshot after reviewing their published primary-treatment cohort designs. '
             'This permission applies to the matched source subsets only and does not lift case-control/case-cohort restrictions in other studies. '
             'Original clinical exports and GSVA scores are unchanged; recovery produces a separate clinical-only snapshot.', '',
             '## Still unresolved: no individual linked outcome labels', '',
             '| Study | Evidence checked | Actual blocker |', '|---|---|---|',
             '| CancerMap | GEO GSE94767 and [DESNT paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC5669460/); the paper explicitly supplies CancerMap clinical information in its supplements | The required clinical workbook is identified, but retrieval returned publisher 403 / PMC browser challenges in this session. No sample-linked table was recovered. This is a retrieval/linkage blocker, not evidence that outcomes do not exist. |',
             '| Den | GEO GSE72291 sample metadata and [primary RT study](https://pubmed.ncbi.nlm.nih.gov/25667284/), plus published reuse | The loaded GEO fields contain age, Gleason, stage and PSA, not individual BCR/metastasis labels. A verified patient-level clinical file/crosswalk was not found in the checked sources. Published totals cannot be assigned to patients. |',
             '| Karnes | GEO GSE62116 and its original study description | GEO documents a case-cohort sample with metastasis outcomes, but those individual labels are absent from our deposited sample metadata. No verified public patient-level file/crosswalk was recovered. Ordinary Cox would additionally require a method accounting for case-cohort sampling. |',
             '| Klein | GEO GSE62667 source metadata and DESNT reuse | No linked event file recovered; also zero eligible modules on the restricted deposited expression panel. Clinical recovery alone would not enable this GSVA comparison. |', '',
             'No authors were contacted. A request to study authors would need the exact sample identifiers and endpoint definitions, not just aggregate event totals. '
             'Search/retrieval failures do not prove data are unavailable elsewhere.', '',
             '## Other limited cohorts', '',
             '- **Sun, Moscow:** event labels exist; the current source exports do not supply verified individual survival durations.',
             '- **Erho:** metastatic-event labels exist; ordinary unweighted Cox is restricted by nested case-control sampling and no verified individual times are linked.',
             '- **CPGEA:** BCR and bone-metastasis labels exist. The field “Month to surgery/BCR” does not establish a common event/censoring duration for all patients; status-only screening is retained.',
             '- **Nakagawa:** PCSM labels and follow-up-related source fields exist. The current panel cannot score the modules, and the outcome-selected design also limits ordinary Cox.',
             '- **Belfast:** complete event/time fields exist; timing/design review remains a separate restriction, so this screen retains status-only analysis.',
             '- **Sboner:** event/time fields exist; outcome-selected sampling means the analysis remains status-only.',
             '- Missing clinical values in CIT, Long, Stockholm and TCGA affect subsets/endpoints; they do not mean the entire study lacks outcomes.', '',
             '## Every annotated endpoint', '',
             '“Complete time” means a positive individual duration plus a known event/censoring label. It does not by itself authorize ordinary Cox.', '',
             '| Study / endpoint | Profiles | Known outcome labels | Events | Complete time records | Modules scored |',
             '|---|---:|---:|---:|---:|---:|']
    for row in result.itertuples():
        lines.append(f'| {row.snapshot} / {row.endpoint.upper()} | {row.profiles} | '
                     f'{row.known_status_after} | {row.events_after} | '
                     f'{row.complete_time_records_after} | {row.scored_modules} |')
    lines += ['', '[Current association results and figures](../gsva_outcomes/README.md) · '
              '[Machine-readable audit](clinical_availability.csv) · [Input provenance](audit_manifest.json)', '']
    (args.out / 'README.md').write_text('\n'.join(lines))
    print(json.dumps({k: v for k, v in summary.items() if k != 'input_sha256'}, indent=2))


if __name__ == '__main__':
    main()
