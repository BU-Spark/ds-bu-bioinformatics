"""Pooled patient-level Cox across cohorts with a study term, plus a PC1 orientation check.

Complements `module-analysis` (per-cohort Cox, then a random-effects meta-analysis) with the model
requested at the 11/16 client meeting: one Cox model over the patients of several cohorts with a
term for study, so differences between datasets are accounted for.

  * Scores come from `module-scores` (<snapshot>_scores.csv) and are already standardized within
    each cohort (mean 0, SD 1), so hazard ratios stay "per SD of score".
  * Each cohort keeps its own endpoint (PFI, BCR, DFS, cancer death). The primary model is
    stratified by study, so every cohort has its own baseline hazard; a model with study as dummy
    covariates is reported as well.
  * Adjusted models add Gleason (three levels: <=6, 7, 8+, so cohorts that record only the total
    score can be included) and pathological T3+. Patients missing a covariate are dropped from that
    model, which removes whole cohorts that do not record it (for example Sboner has no stage).
  * Benjamini-Hochberg q-values are computed across modules within each model.

The orientation check re-derives each module score and reports its correlation with the mean
standardized expression of the module genes. The scoring rule flips PC1 so this correlation is
positive (higher score = higher module expression); a low value means the module's genes are not
co-expressed in that cohort, so PC1 summarizes them poorly.

Outputs (in --output-dir): pooled_cox.csv (long), pooled_cox_wide.csv, pooled_cohorts.csv and,
with --modules, pc1_orientation.csv; forest_top.csv and forest_top.png (per-cohort and pooled HRs for
the top modules, each cohort labelled with its endpoint, plus a proportional-hazards test per fit).
"""
from __future__ import annotations

import argparse
import json
import math
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from ds_bu_bioinformatics.module_analysis import bh, grade_from_patterns, grade_from_text, load_labels, number, pt3_plus
from ds_bu_bioinformatics.module_scores import endpoint, load_dataset, load_modules, module_matrix, pca_score

# Cohorts in the five-cohort summary presented on 11/16; Taylor and Long are provisional.
RELIABLE = ('tcga-prad', 'stockholm', 'mortensen', 'sboner', 'cambridge')
LOW_COHERENCE = 0.5


def gleason_from_grade_group(grade_group: pd.Series) -> pd.Series:
    """0: Gleason <=6 (GG1), 1: Gleason 7 (GG2-3), 2: Gleason 8-10 (GG4-5)."""
    return grade_group.map({1.0: 0.0, 2.0: 1.0, 3.0: 1.0, 4.0: 2.0, 5.0: 2.0})


def gleason_from_total(total: pd.Series) -> pd.Series:
    """Same three levels from a total Gleason score, for cohorts without primary/secondary patterns."""
    t = number(total)
    if ((t < 2) | (t > 10)).any():
        raise ValueError(f'Gleason score outside 2-10: {sorted(t[(t < 2) | (t > 10)].unique())}')
    return pd.Series(np.select([t <= 6, t == 7], [0.0, 1.0], 2.0), index=total.index).where(t.notna())


def _none(clinical: pd.DataFrame) -> pd.Series:
    return pd.Series(np.nan, index=clinical.index)


# Snapshot name prefix -> (gleason, pt3_plus) from that cohort's processed clinical.csv.
CLINICAL = {
    'tcga-prad': (lambda c: gleason_from_grade_group(grade_from_patterns(c['legacy_patient__GLEASON_PATTERN_PRIMARY'],
                                                                         c['legacy_patient__GLEASON_PATTERN_SECONDARY'])),
                  lambda c: pt3_plus(c['path_t_group'])),
    'cambridge': (lambda c: gleason_from_grade_group(grade_from_text(c['geo__tumour_gleason'])),
                  lambda c: pt3_plus(c['geo__pathology_stage'])),
    'stockholm': (lambda c: gleason_from_grade_group(grade_from_text(c['geo__tumour_gleason'])),
                  lambda c: pt3_plus(c['geo__pathology_stage'])),
    'mortensen': (lambda c: gleason_from_total(c['geo__gleason_grade']), lambda c: pt3_plus(c['geo__t_stage'])),
    # Watchful-waiting TURP cohort: GEO records a cohort-level stage only, so no per-patient T stage.
    'sboner': (lambda c: gleason_from_total(c['gleason_score']), _none),
}


def harmonized_clinical(clinical: pd.DataFrame, dataset: str) -> pd.DataFrame:
    """gleason_cat and pt3_plus for one cohort; all missing when the cohort has no mapping."""
    spec = next((v for k, v in CLINICAL.items() if dataset.startswith(k)), None)
    if spec is None:
        return pd.DataFrame({'gleason_cat': np.nan, 'pt3_plus': np.nan}, index=clinical.index)
    gleason, stage = spec
    return pd.DataFrame({'gleason_cat': gleason(clinical).astype(float), 'pt3_plus': stage(clinical).astype(float)},
                        index=clinical.index)


def cohort_frame(processed: Path, scores: pd.DataFrame) -> pd.DataFrame:
    """Eligible patients of one cohort: study, endpoint, months, event, clinical covariates and score columns.

    `scores` is indexed by sample_id in clinical.csv order (as module-scores writes it)."""
    name = processed.name
    clinical = pd.read_csv(processed / 'clinical.csv', dtype={'sample_id': str}, low_memory=False)
    metadata = json.loads((processed / 'metadata.json').read_text())
    if scores.index.tolist() != clinical.sample_id.tolist():
        raise ValueError(f'{name}: score samples do not match clinical.csv; rerun module-scores')
    endpoint_name, event, months, eligible = endpoint(clinical, metadata, name)
    covariates = harmonized_clinical(clinical, name)
    frame = pd.DataFrame({'study': name, 'endpoint': endpoint_name, 'months': months.to_numpy(float),
                          'event': event.to_numpy(float), 'gleason_cat': covariates.gleason_cat.to_numpy(),
                          'pt3_plus': covariates.pt3_plus.to_numpy()}, index=clinical.sample_id)
    return frame.join(scores)[eligible]


def pool(data_dir: Path, scores_dir: Path, datasets) -> pd.DataFrame:
    frames = []
    for name in datasets:
        scores = pd.read_csv(scores_dir / f'{name}_scores.csv', dtype={'sample_id': str}).set_index('sample_id')
        frames.append(cohort_frame(data_dir / 'processed' / name, scores))
    return pd.concat(frames)


# model -> (adjustment covariates, strata). 'study' as a covariate is expanded to dummies.
MODELS = {
    'stratified': ([], 'study'),
    'study_covariate': (['study'], None),
    'strat_adj_gleason': (['gleason_cat'], 'study'),
    'strat_adj_gleason_pt3': (['gleason_cat', 'pt3_plus'], 'study'),
}


def design(frame: pd.DataFrame, terms: list[str], covariates: list[str], strata: str | None) -> pd.DataFrame:
    """Complete-case design matrix: terms, dummy-coded covariates, months, event (+ strata column)."""
    needed = terms + [c for c in covariates if c != 'study'] + ['months', 'event']
    frame = frame.dropna(subset=needed)
    parts = [frame[terms]]
    for c in covariates:
        if c in ('study', 'gleason_cat'):
            parts.append(pd.get_dummies(frame[c], prefix=c, drop_first=True, dtype=float))
        else:
            parts.append(frame[[c]])
    x = pd.concat(parts, axis=1)
    x = x.loc[:, [c for c in x if c in terms or x[c].nunique() > 1]]
    x[['months', 'event']] = frame[['months', 'event']]
    if strata:
        x[strata] = frame[strata]
    return x


def fit_cox(frame: pd.DataFrame, terms: list[str], covariates=(), strata: str | None = None,
            check_ph: bool = False) -> dict:
    """Cox fit; returns hazard ratio, 95% CI and p for each term plus n, events, cohorts and C-index.

    With check_ph, also the proportional-hazards test p for each term (scaled Schoenfeld residuals
    against rank of time); a small value means the hazard ratio changes over follow-up."""
    from lifelines import CoxPHFitter
    x = design(frame, list(terms), list(covariates), strata)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        fit = CoxPHFitter().fit(x, duration_col='months', event_col='event', strata=[strata] if strata else None)
    out = {'n': len(x), 'events': int(x.event.sum()), 'cohorts': int(frame.loc[x.index, 'study'].nunique()),
           'c_index': float(fit.concordance_index_)}
    for t in terms:
        row = fit.summary.loc[t]
        out.update({f'{t}_hr': float(row['exp(coef)']), f'{t}_ci_low': float(row['exp(coef) lower 95%']),
                    f'{t}_ci_high': float(row['exp(coef) upper 95%']), f'{t}_p': float(row['p'])})
    if check_ph:
        from lifelines.statistics import proportional_hazard_test
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            test = proportional_hazard_test(fit, x, time_transform='rank').summary
        for t in terms:
            out[f'{t}_ph_p'] = float(test.loc[t, 'p'])
    return out


def pooled_table(pooled: pd.DataFrame, score_columns, models=None) -> pd.DataFrame:
    """One row per score and model, with BH q-values across scores within each model."""
    rows = []
    for column in score_columns:
        for model, (covariates, strata) in (models or MODELS).items():
            record = {'module': column, 'model': model}
            try:
                result = fit_cox(pooled, [column], covariates, strata)
                record.update({k.replace(f'{column}_', ''): v for k, v in result.items()})
            except Exception as error:   # convergence failures are reported, not fatal
                record['note'] = f'Cox fit failed: {error}'
            rows.append(record)
    table = pd.DataFrame(rows)
    table['q'] = table.groupby('model').p.transform(lambda p: pd.Series(bh(p), index=p.index))
    return table


# Cohorts sampled on outcome. Sboner is an extreme-groups case-control design (lethal vs indolent), so its
# Cox hazard ratios are not cohort estimates; the forest plot adds a pooled fit without it.
CASE_CONTROL = ('sboner',)

# Pooled rows of the forest plot: label -> (covariates, strata, drop case-control cohorts).
FOREST_MODELS = {
    'Pooled, stratified by study': ([], 'study', False),
    'Pooled, without Sboner': ([], 'study', True),
    'Pooled + Gleason': (['gleason_cat'], 'study', False),
    'Pooled + Gleason + pT3+': (['gleason_cat', 'pt3_plus'], 'study', False),
}


def _forest_fit(frame: pd.DataFrame, column: str, covariates, strata, **record) -> dict:
    record['module'] = column
    try:
        result = fit_cox(frame, [column], covariates, strata, check_ph=True)
        record.update({k.replace(f'{column}_', ''): v for k, v in result.items()})
    except Exception as error:   # missing module or convergence failure: reported, not fatal
        record['note'] = f'Cox fit failed: {error}'
    return record


def forest_table(pooled: pd.DataFrame, extra: dict, columns) -> pd.DataFrame:
    """Per-cohort and pooled Cox estimates for each score column, in plotting order.

    Pooled cohorts come first, then `extra` (name -> cohort_frame) cohorts that are shown but not pooled,
    then the FOREST_MODELS rows. Every row has its own proportional-hazards test (ph_p)."""
    cohorts = [(name, group, 'cohort') for name, group in pooled.groupby('study')]
    cohorts += [(name, extra[name], 'not_pooled') for name in sorted(extra)]
    rows = []
    for column in columns:
        for name, group, kind in cohorts:
            rows.append(_forest_fit(group, column, [], None, row=name, kind=kind, endpoint=group.endpoint.iat[0]))
        for label, (covariates, strata, drop) in FOREST_MODELS.items():
            frame = pooled[~pooled.study.str.startswith(CASE_CONTROL)] if drop else pooled
            rows.append(_forest_fit(frame, column, covariates, strata, row=label, kind='pooled', endpoint='mixed'))
    return pd.DataFrame(rows)


def _fmt(r) -> str:
    if pd.isna(r.get('hr')):
        return 'not fitted'
    mark = ' †' if r.get('ph_p', np.nan) < 0.05 else ''
    return f"{r['hr']:.2f} ({r['ci_low']:.2f}–{r['ci_high']:.2f}){mark}"


def forest_plot(table: pd.DataFrame, labels: dict, path: Path, caption: str) -> None:
    """One panel per score: cohorts (endpoint and events in the label), then pooled diamonds.

    `table` needs module, row, kind (cohort / not_pooled / pooled), endpoint, hr, ci_low, ci_high, p, n,
    events and optionally ph_p; rows are drawn in the order of the first module."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from ds_bu_bioinformatics.module_analysis import BLUE, GRID, INK, MUTED, SECONDARY, SURFACE, _style

    modules = list(dict.fromkeys(table.module))
    order = table[table.module == modules[0]].reset_index(drop=True)
    y, ylabels, last = [], [], None
    for i, r in order.iterrows():
        position = (y[-1] + 1 if y else 0) + (0.6 if last is not None and r.kind != last and 'pooled' in (r.kind, last) else 0)
        y.append(position)
        last = r.kind
        size = f"{int(r.events)} events" if pd.notna(r.get('events')) else ''
        if r.kind == 'pooled':
            ylabels.append(f'{r.row} ({int(r.n)} pts, {size})' if pd.notna(r.get('n')) else r.row)
        else:
            tag = ', not pooled' if r.kind == 'not_pooled' else ''
            ylabels.append(f'{r.row} · {str(r.endpoint).upper()} ({size}{tag})')
    finite = table[np.isfinite(table.ci_low) & np.isfinite(table.ci_high)] if 'ci_low' in table else table.iloc[:0]
    low = float(np.clip(finite.ci_low.min(), 0.2, 0.7)) if len(finite) else 0.5
    high = float(np.clip(finite.ci_high.max(), 1.5, 5.0)) if len(finite) else 2.0

    cols = 1 if len(modules) == 1 else 2
    nrows = math.ceil(len(modules) / cols)
    fig, axes = plt.subplots(nrows, cols, figsize=(7.2 * cols + 1.2, (0.3 * len(order) + 1.1) * nrows),
                             facecolor=SURFACE, squeeze=False)
    for index, (ax, module) in enumerate(zip(axes.flat, modules)):
        _style(ax)
        ax.set_xscale('log')
        ax.set_xlim(low / 1.15, high * 1.15)
        ax.axvline(1.0, color=MUTED, linewidth=1, zorder=1)
        ax.grid(axis='x', color=GRID, linewidth=0.6, zorder=0)
        rows = table[table.module == module].set_index('row')
        for position, r in zip(y, order.itertuples()):
            if r.row not in rows.index:
                continue
            record = rows.loc[r.row]
            if pd.notna(record.get('hr')):
                lo, hi = max(record.ci_low, low / 1.15), min(record.ci_high, high * 1.15)
                significant = record.p < 0.05
                if record.kind == 'pooled':
                    ax.plot([lo, hi], [position, position], color=INK, linewidth=2, zorder=2)
                    ax.plot(record.hr, position, 'D', markersize=7, color=INK if significant else SURFACE,
                            markeredgecolor=INK, markeredgewidth=1.5, zorder=3)
                else:
                    color = BLUE if record.kind == 'cohort' else MUTED
                    ax.plot([lo, hi], [position, position], color=color, linewidth=2, solid_capstyle='round', zorder=2)
                    ax.plot(record.hr, position, 'o', markersize=7, markeredgewidth=1.5, markeredgecolor=color,
                            markerfacecolor=color if significant else SURFACE, zorder=3)
            ax.text(1.02, position, _fmt(record), transform=ax.get_yaxis_transform(), va='center', ha='left',
                    fontsize=7.5, color=INK if record.kind != 'not_pooled' else SECONDARY)
        ax.set_ylim(max(y) + 0.7, -0.7)
        ax.set_yticks(y, ylabels if index % cols == 0 else [''] * len(y))
        ticks = [t for t in (0.25, 0.5, 0.7, 1, 1.4, 2, 3, 4) if low / 1.15 <= t <= high * 1.15]
        ax.set_xticks(ticks, [f'{t:g}' for t in ticks])
        ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax.set_title(labels.get(module, module), color=INK, fontsize=10, loc='left')
    for ax in list(axes.flat)[len(modules):]:
        ax.set_visible(False)
    fig.supxlabel(caption, color=SECONDARY, fontsize=8)
    fig.tight_layout(w_pad=9)
    fig.savefig(path, dpi=160, facecolor=SURFACE)
    plt.close(fig)


FOREST_CAPTION = ('HR per SD of score (log scale), 95% CI. Blue circles: pooled cohorts; grey: shown, not pooled; '
                  'filled = p < 0.05. Diamonds: pooled Cox stratified by study. † = proportional-hazards test p < 0.05.\n'
                  'Each cohort keeps its own endpoint. "+ Gleason + pT3+" also drops Sboner (no stage). '
                  'Sboner is an extreme-groups case-control sample (lethal vs indolent).')


def orientation_check(data_dir: Path, scores_dir: Path, modules: dict, datasets) -> pd.DataFrame:
    rows = []
    for name in datasets:
        expression, genes, *_ = load_dataset(data_dir / 'processed' / name)
        saved = pd.read_csv(scores_dir / f'{name}_scores.csv', dtype={'sample_id': str}).set_index('sample_id')
        for module, symbols in modules.items():
            if module not in saved:
                continue
            matrix = module_matrix(expression, genes, symbols)
            z = matrix.sub(matrix.mean(axis=1), axis=0).div(matrix.std(axis=1, ddof=1), axis=0)
            score, variance, loadings = pca_score(matrix)
            stored = saved[module].reindex(score.index)
            rows.append({'dataset': name, 'module': module, 'genes_used': len(matrix),
                         'corr_with_mean_expression': float(np.corrcoef(stored, z.mean(axis=0))[0, 1]),
                         'matches_stored_score': bool(np.allclose(stored, score, atol=1e-6)),
                         'share_positive_loadings': float((loadings > 0).mean()), 'pc1_variance': variance})
    table = pd.DataFrame(rows)
    table['low_coherence'] = table.corr_with_mean_expression < LOW_COHERENCE
    return table


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--data-dir', type=Path, default=Path('data'), help='Folder containing processed/<snapshot>')
    parser.add_argument('--scores-dir', type=Path, help='module-scores output; default <data-dir>/analysis/module_scores')
    parser.add_argument('--dataset', action='append', default=[],
                        help='Snapshot to pool (repeatable). Default: the five reliable cohorts found in --scores-dir')
    parser.add_argument('--modules', type=Path, help='gene,module CSV; enables the PC1 orientation check')
    parser.add_argument('--module-info', type=Path, help='module,category,annotation CSV for readable labels')
    parser.add_argument('--output-dir', type=Path, help='Default: <scores-dir>/pooled')
    parser.add_argument('--forest-top', type=int, default=8,
                        help='Forest plot of the N modules with the smallest stratified p (0 = no plot)')
    parser.add_argument('--forest-module', action='append', default=[],
                        help='Module to show in the forest plot instead of the top N (repeatable)')
    args = parser.parse_args(argv)
    scores_dir = args.scores_dir or args.data_dir / 'analysis' / 'module_scores'
    output = args.output_dir or scores_dir / 'pooled'
    output.mkdir(parents=True, exist_ok=True)
    datasets = args.dataset or sorted(p.name[:-len('_scores.csv')] for p in scores_dir.glob('*_scores.csv')
                                      if p.name.startswith(RELIABLE))
    if not datasets:
        parser.error(f'no score files for {RELIABLE} in {scores_dir}')

    pooled = pool(args.data_dir, scores_dir, datasets)
    score_columns = [c for c in pooled.columns
                     if c not in {'study', 'endpoint', 'months', 'event', 'gleason_cat', 'pt3_plus'}]
    cohorts = pooled.groupby('study').agg(endpoint=('endpoint', 'first'), patients=('event', 'size'),
                                          events=('event', 'sum'),
                                          gleason_missing=('gleason_cat', lambda s: int(s.isna().sum())),
                                          pt3_missing=('pt3_plus', lambda s: int(s.isna().sum())))
    cohorts.to_csv(output / 'pooled_cohorts.csv')
    table = pooled_table(pooled, score_columns)
    if args.module_info:
        info = pd.read_csv(args.module_info)[['module', 'category', 'annotation']]
        table = table.merge(info, on='module', how='left')
    table.to_csv(output / 'pooled_cox.csv', index=False)
    wide = table.pivot(index='module', columns='model', values=['hr', 'ci_low', 'ci_high', 'p', 'q'])
    wide.columns = [f'{model}_{value}' for value, model in wide.columns]
    wide.sort_values('stratified_p').to_csv(output / 'pooled_cox_wide.csv')

    print(cohorts.to_string(), '\n')
    for model in MODELS:
        m = table[table.model == model]
        sig = m[m.q < 0.05]
        print(f'{model:24s} q < 0.05: {len(sig):3d} of {int(m.p.notna().sum())} '
              f'(higher risk {int((sig.hr > 1).sum())}, lower risk {int((sig.hr < 1).sum())}); '
              f'patients {int(m.n.max())}, cohorts {int(m.cohorts.max())}')
    if args.modules:
        orientation = orientation_check(args.data_dir, scores_dir, load_modules(args.modules), datasets)
        orientation.to_csv(output / 'pc1_orientation.csv', index=False)
        print(f'\nPC1 orientation: {len(orientation)} scores, stored scores reproduced: '
              f'{orientation.matches_stored_score.mean():.0%}, positive correlation with mean expression: '
              f'{(orientation.corr_with_mean_expression > 0).mean():.0%}, '
              f'low coherence (< {LOW_COHERENCE}): {int(orientation.low_coherence.sum())}')
    if args.forest_module or args.forest_top > 0:
        stratified = table[table.model == 'stratified'].dropna(subset=['p'])
        shown = args.forest_module or stratified.nsmallest(args.forest_top, 'p').module.tolist()
        extra = {}   # other scored cohorts (e.g. provisional Taylor, Long): plotted, not pooled
        for path in sorted(scores_dir.glob('*_scores.csv')):
            name = path.name[:-len('_scores.csv')]
            processed = args.data_dir / 'processed' / name
            if name in datasets or not (processed / 'clinical.csv').exists():
                continue
            try:
                extra[name] = cohort_frame(processed, pd.read_csv(path, dtype={'sample_id': str}).set_index('sample_id'))
            except ValueError as error:
                print(f'Forest plot: skipping {name}: {error}')
        forest = forest_table(pooled, extra, shown)
        forest.to_csv(output / 'forest_top.csv', index=False)
        forest_plot(forest, load_labels(args.module_info), output / 'forest_top.png', FOREST_CAPTION)
        violations = forest[forest.ph_p < 0.05] if 'ph_p' in forest else forest.iloc[:0]
        print(f'\nForest plot: {len(shown)} modules, {forest.row.nunique()} rows; '
              f'proportional-hazards p < 0.05 in {len(violations)} of {int(forest.hr.notna().sum())} fits')
    print(f'\nWrote {output}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
