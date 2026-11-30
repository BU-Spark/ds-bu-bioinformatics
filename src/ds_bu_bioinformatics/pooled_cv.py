"""Pooled test of whether atlas modules add to Gleason (and stage) with more events.

One Cox model over the patients of several cohorts, stratified by study (each cohort keeps its own baseline
hazard and its own endpoint, as in `pooled-analysis`). Two questions are asked of every candidate feature set
(Gleason alone, Gleason + modules, ...):

  * Likelihood-ratio test (unpenalized): does adding the features improve the fit over the clinical model?
  * Repeated 5-fold cross-validation (folds assigned within each cohort, ridge penalty chosen by inner CV on the
    training folds): the C-index is computed within each held-out cohort fold, averaged per cohort, and the
    delta against the clinical model is reported per cohort and averaged over cohorts.

Clinical sets: `gleason` (grade group, recorded in every cohort) and `gleason+t3` (adds pathological/clinical T3+,
which drops cohorts without a stage column). Feature sets: the six biology groups, the 13 atlas-priority modules
(those scorable in every pooled cohort) and all shared modules.

Comparators (same pooled model, each added to the clinical set): the Decipher gene-set score (directions learned in
Erho, so no outcome leakage here), the 200 most variable genes common to every pooled cohort, and the Decipher score
combined with the 13 priority modules. Decipher and gene features are z-scored within each cohort, like module scores.
`--endpoint-group bcr` pools only cohorts that share an endpoint (Tareq's suggestion); the default pools all.

Caveats: cohorts have different endpoints and are not relabeled; the same Gleason/stage coding is used for all.
"""
from __future__ import annotations

import argparse
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from ds_bu_bioinformatics.decipher import load_gene_set
from ds_bu_bioinformatics.prediction_eval import _cindex, folds, load_cohort

PRIORITY = ('L12', 'L156', 'L15', 'L18', 'L20', 'L24', 'L58', 'L60', 'L64', 'L72', 'L97', 'L164', 'L166')
PENALTIES = (0.01, 0.1, 1.0, 10.0)


def _fit(frame: pd.DataFrame, cols: list[str], penalizer: float):
    from lifelines import CoxPHFitter
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        return CoxPHFitter(penalizer=penalizer, l1_ratio=0.0).fit(
            frame[cols + ['months', 'event', 'cohort']], duration_col='months', event_col='event', strata=['cohort'])


def _z(frame: pd.DataFrame) -> pd.DataFrame:
    return (frame - frame.mean()) / frame.std(ddof=1).replace(0, 1.0)


def common_genes(use: list[dict], top: int) -> list[str]:
    """Genes present in every cohort, ranked by mean within-cohort variance rank (high variance first)."""
    shared = set.intersection(*(set(c['genes'].columns) for c in use))
    ranks = pd.concat([c['genes'][sorted(shared)].var(ddof=1).rank(ascending=False) for c in use], axis=1).mean(axis=1)
    return ranks.sort_values().head(top).index.tolist()


def build_table(cohorts: list[dict], clinical_cols: list[str], top_genes: int = 200):
    """Stack cohorts that record every clinical column; return (table, groups, modules, genes)."""
    use = [c for c in cohorts if all(col in c['clinical'].columns for col in clinical_cols)]
    modules = sorted(set.intersection(*(set(c['modules'].columns) for c in use)))
    groups = sorted(set.intersection(*(set(c['groups'].columns) for c in use)))
    genes = common_genes(use, top_genes)
    frames = [pd.concat([c['modules'][modules], c['groups'][groups].add_prefix('grp_'), c['clinical'][clinical_cols],
                         _z(c['decipher'][['decipher_signed']]), _z(c['genes'][genes]).add_prefix('gene_')], axis=1
                        ).assign(months=c['months'], event=c['event'], cohort=c['name']) for c in use]
    table = pd.concat(frames, ignore_index=True).dropna().reset_index(drop=True)
    return table, ['grp_' + g for g in groups], modules, ['gene_' + g for g in genes]


def feature_sets(table_groups: list[str], modules: list[str], genes: list[str], clinical: list[str]) -> dict[str, list[str]]:
    priority = [m for m in PRIORITY if m in modules]
    return {'clinical': clinical,
            'decipher+clinical': ['decipher_signed'] + clinical,
            'genes+clinical': genes + clinical,
            'groups+clinical': table_groups + clinical,
            'priority_modules+clinical': priority + clinical,
            'all_modules+clinical': modules + clinical,
            'priority_modules+decipher+clinical': priority + ['decipher_signed'] + clinical}


def likelihood_ratio(table: pd.DataFrame, sets: dict[str, list[str]]) -> pd.DataFrame:
    from scipy.stats import chi2
    base = _fit(table, sets['clinical'], 0.0)
    rows = []
    for label, cols in sets.items():
        if label == 'clinical':
            continue
        full = _fit(table, cols, 1e-4)   # tiny ridge keeps near-collinear module sets estimable
        df = len(cols) - len(sets['clinical'])
        stat = max(2 * (full.log_likelihood_ - base.log_likelihood_), 0.0)
        rows.append({'feature_set': label, 'added_features': df, 'lr_stat': stat, 'p_value': float(chi2.sf(stat, df))})
    return pd.DataFrame(rows)


def _standardize(train: pd.DataFrame, test: pd.DataFrame, cols: list[str]):
    mean, sd = train[cols].mean(), train[cols].std(ddof=1).replace(0, 1.0)
    a, b = train.copy(), test.copy()
    a[cols], b[cols] = (train[cols] - mean) / sd, (test[cols] - mean) / sd
    return a, b


def _best_penalty(train: pd.DataFrame, cols: list[str], seed: int) -> float:
    label = np.zeros(len(train), dtype=int)
    for _, idx in train.groupby('cohort').indices.items():
        label[idx] = folds(train.event.to_numpy()[idx], 3, np.random.default_rng(seed + len(idx)))
    best, best_score = PENALTIES[0], -np.inf
    for pen in PENALTIES:
        scores = []
        for f in range(3):
            tr, va = train[label != f], train[label == f]
            model = _fit(tr, cols, pen)
            risk = model.predict_partial_hazard(va[cols]).to_numpy()
            per = [_cindex(g.months.to_numpy(), g.event.to_numpy(), risk[i])
                   for i, g in ((np.where(va.cohort.to_numpy() == c)[0], va[va.cohort == c]) for c in va.cohort.unique())
                   if g.event.sum() >= 2]
            scores.append(np.mean(per))
        if np.mean(scores) > best_score:
            best, best_score = pen, float(np.mean(scores))
    return best


def cross_validate(table: pd.DataFrame, sets: dict[str, list[str]], repeats: int, k: int, seed: int) -> pd.DataFrame:
    rows = []
    for r in range(repeats):
        label = np.zeros(len(table), dtype=int)
        for _, idx in table.groupby('cohort').indices.items():
            label[idx] = folds(table.event.to_numpy()[idx], k, np.random.default_rng(seed + r))
        for f in range(k):
            train, test = table[label != f].reset_index(drop=True), table[label == f].reset_index(drop=True)
            for name, cols in sets.items():
                a, b = _standardize(train, test, cols)
                model = _fit(a, cols, _best_penalty(a, cols, seed + r))
                risk = model.predict_partial_hazard(b[cols]).to_numpy()
                for cohort in test.cohort.unique():
                    m = (test.cohort == cohort).to_numpy()
                    if test.event[m].sum() >= 2:
                        rows.append({'repeat': r, 'fold': f, 'cohort': cohort, 'feature_set': name,
                                     'c_index': _cindex(test.months[m].to_numpy(), test.event[m].to_numpy(), risk[m])})
        print(f'  repeat {r + 1}/{repeats} done', flush=True)
    return pd.DataFrame(rows)


def summarize(cv: pd.DataFrame) -> pd.DataFrame:
    per = cv.groupby(['feature_set', 'cohort', 'repeat']).c_index.mean().reset_index()
    wide = per.pivot_table(index=['cohort', 'repeat'], columns='feature_set', values='c_index')
    out = []
    for name in wide.columns:
        delta = (wide[name] - wide['clinical']) if name != 'clinical' else pd.Series(np.nan, index=wide.index)
        by_repeat = pd.DataFrame({'c': wide[name], 'd': delta}).groupby('repeat').mean()   # average over cohorts
        by_cohort = pd.DataFrame({'c': wide[name], 'd': delta}).groupby('cohort').mean()
        out.append({'feature_set': name, 'c_index_mean_over_cohorts': by_repeat.c.mean(),
                    'delta_vs_clinical': by_repeat.d.mean() if name != 'clinical' else np.nan,
                    'delta_sd_over_repeats': by_repeat.d.std(ddof=1) if name != 'clinical' else np.nan,
                    'cohorts_improved': int((by_cohort.d > 0).sum()) if name != 'clinical' else np.nan,
                    'cohorts': len(by_cohort)})
    return pd.DataFrame(out)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--data-dir', type=Path, default=Path('data'))
    parser.add_argument('--scores-dir', type=Path, required=True)
    parser.add_argument('--module-info', type=Path, default=Path('modules/camplab_modules_info.csv'))
    parser.add_argument('--snapshot', action='append', help='Cohort snapshot (repeatable); default: all with scores')
    parser.add_argument('--endpoint', action='append', default=[], metavar='SNAPSHOT=ENDPOINT')
    parser.add_argument('--endpoint-group', help='Pool only cohorts with this endpoint, e.g. bcr (default: all cohorts)')
    parser.add_argument('--decipher-gene-set', type=Path, default=Path('modules/decipher_erho2013.csv'))
    parser.add_argument('--top-genes', type=int, default=200)
    parser.add_argument('--repeats', type=int, default=5)
    parser.add_argument('--folds', type=int, default=5)
    parser.add_argument('--seed', type=int, default=0)
    parser.add_argument('--output-dir', type=Path, default=Path('data/analysis/pooled_cv'))
    args = parser.parse_args(argv)
    from ds_bu_bioinformatics.prediction_eval import MIN_EVENTS, group_scores
    root = args.data_dir / 'processed'
    names = args.snapshot or sorted(p.name[:-len('_scores.csv')] for p in args.scores_dir.glob('*_scores.csv'))
    overrides = dict(item.split('=', 1) for item in args.endpoint)
    info = pd.read_csv(args.module_info)
    gene_set = load_gene_set(args.decipher_gene_set)
    cohorts = []
    for name in names:
        cohort = load_cohort(root / name, args.scores_dir, 3000, gene_set, overrides.get(name), None, info)
        if cohort['event'].sum() >= MIN_EVENTS and (not args.endpoint_group or cohort['endpoint'] == args.endpoint_group):
            cohorts.append(cohort)
    print('pooling:', ', '.join(f"{c['name']}({c['endpoint']})" for c in cohorts), flush=True)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    lr_rows, cv_rows, summary_rows = [], [], []
    for label, clin in (('gleason', ['gleason_group']), ('gleason+t3', ['gleason_group', 't3_plus'])):
        table, groups, modules, genes = build_table(cohorts, clin, args.top_genes)
        used = sorted(table.cohort.unique())
        events = int(table.event.sum())
        print(f'{label}: {len(table)} patients, {events} events, {len(used)} cohorts, {len(modules)} shared modules, {len(genes)} shared genes', flush=True)
        sets = feature_sets(groups, modules, genes, clin)
        lr = likelihood_ratio(table, sets).assign(clinical=label, patients=len(table), events=events, cohorts=len(used))
        lr_rows.append(lr)
        cv = cross_validate(table, sets, args.repeats, args.folds, args.seed).assign(clinical=label)
        cv_rows.append(cv)
        summary_rows.append(summarize(cv).assign(clinical=label, patients=len(table), events=events, cohorts_pooled=len(used)))
    lr, cv, summary = pd.concat(lr_rows), pd.concat(cv_rows), pd.concat(summary_rows)
    lr.to_csv(args.output_dir / 'likelihood_ratio.csv', index=False, float_format='%.5g')
    cv.to_csv(args.output_dir / 'cv_results.csv', index=False, float_format='%.5g')
    summary.to_csv(args.output_dir / 'summary.csv', index=False, float_format='%.5g')
    print(lr.to_string(index=False))
    print(summary.to_string(index=False))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
