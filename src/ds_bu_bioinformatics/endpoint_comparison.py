"""Compare module-score associations across two or more endpoints of the same cohort.

Built for Belfast (GSE116918), the only cohort with both BCR and metastasis, but it works for any
cohort with several eligible time-to-event endpoints (for example TCGA PFI vs OS).

The same PCA scores (from pca_all_cohorts or module-scores) and the same processed snapshot are used
for every endpoint, so differences between endpoints are not caused by different builds or scores.

Per endpoint and module:
  - unadjusted Cox hazard ratio per SD of score (module_scores.survival);
  - clinically adjusted Cox hazard ratio, using the cohort's covariates from module_analysis.COVARIATES
    (left empty when the cohort has no covariate mapping);
  - Benjamini-Hochberg q-values across modules, within each endpoint and model (module_analysis.bh);
  - events among patients above and below the median score.

Outputs (in --output-dir): comparison.csv, summary.md and, when --module is given, km.png
(Kaplan-Meier curves, high vs low score, one row per endpoint).
"""
from __future__ import annotations

import argparse
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from ds_bu_bioinformatics.module_analysis import bh, clinical_covariates, covariate_spec, cox
from ds_bu_bioinformatics.module_scores import survival

ELIGIBLE_TRUE = {'true', '1', '1.0'}


def endpoint_data(clinical: pd.DataFrame, name: str):
    """(eligible mask, months, event) for one endpoint, following the shared endpoint contract."""
    needed = [f'{name}_event', f'{name}_months', f'{name}_eligible']
    absent = [c for c in needed if c not in clinical]
    if absent:
        raise ValueError(f'endpoint {name!r} needs column(s) {absent}')
    eligible = clinical[f'{name}_eligible'].astype(str).str.strip().str.lower().isin(ELIGIBLE_TRUE).to_numpy()
    months = pd.to_numeric(clinical[f'{name}_months'], errors='coerce')
    event = pd.to_numeric(clinical[f'{name}_event'], errors='coerce')
    eligible = eligible & months.notna().to_numpy() & event.notna().to_numpy()
    return eligible, months, event


def compare(scores: pd.DataFrame, clinical: pd.DataFrame, dataset: str, endpoints: list[str]) -> pd.DataFrame:
    """One row per endpoint x module. clinical must be indexed like scores (sample_id)."""
    clinical = clinical.reindex(scores.index)
    covariates = clinical_covariates(clinical, dataset) if covariate_spec(dataset) else None
    tables = []
    for name in endpoints:
        eligible, months, event = endpoint_data(clinical, name)
        rows = []
        for module in scores.columns:
            score = scores[module]
            use = eligible & score.notna().to_numpy()
            row = {'dataset': dataset, 'endpoint': name, 'module': module,
                   'eligible': int(use.sum()), 'events': int(event[use].sum())}
            row.update(survival(score[use], months[use], event[use]))
            high = score[use] > score[use].median()
            row['events_high_score'] = int(event[use][high.to_numpy()].sum())
            row['events_low_score'] = int(event[use][~high.to_numpy()].sum())
            row.update(adjusted(score[use], months[use], event[use],
                                None if covariates is None else covariates[use]))
            rows.append(row)
        table = pd.DataFrame(rows)
        table['q_value'] = bh(table.p_value)
        table['adj_q_value'] = bh(table.adj_p_value)
        tables.append(table)
    return pd.concat(tables, ignore_index=True)


def adjusted(score, months, event, covariates) -> dict:
    empty = {'adj_hazard_ratio_per_sd': np.nan, 'adj_hr_ci_low': np.nan, 'adj_hr_ci_high': np.nan,
             'adj_p_value': np.nan, 'adj_complete_cases': 0, 'adj_events': 0, 'covariates': ''}
    if covariates is None or covariates.empty:
        return empty
    frame = pd.concat([score.rename('score'), covariates, months.rename('months'), event.rename('event')], axis=1).dropna()
    if frame.event.sum() == 0:
        return empty
    row = cox(frame).summary.loc['score']
    return {'adj_hazard_ratio_per_sd': float(row['exp(coef)']), 'adj_hr_ci_low': float(row['exp(coef) lower 95%']),
            'adj_hr_ci_high': float(row['exp(coef) upper 95%']), 'adj_p_value': float(row['p']),
            'adj_complete_cases': len(frame), 'adj_events': int(frame.event.sum()),
            'covariates': ', '.join(covariates.columns)}


def fmt(hr, low, high, q) -> str:
    if pd.isna(hr):
        return 'not fit'
    return f'{hr:.2f} ({low:.2f}–{high:.2f})' + (f', q = {q:.3f}' if q < 0.05 else ', n.s.')


def markdown(table: pd.DataFrame, focus: list[str], labels: dict) -> str:
    dataset = table.dataset.iloc[0]
    lines = [f'# Endpoint comparison: {dataset}', '', '## Endpoints', '',
             '| Endpoint | Eligible | Events | Adjusted on (events) | Covariates | Modules q < 0.05, unadjusted | Modules q < 0.05, adjusted |',
             '|---|---:|---:|---|---|---|---|']
    for name, t in table.groupby('endpoint', sort=False):
        first = t.iloc[0]
        sig = sorted(t[t.q_value < 0.05].module, key=lambda m: (len(m), m))
        adj = sorted(t[t.adj_q_value < 0.05].module, key=lambda m: (len(m), m))
        adj_on = f'{int(first.adj_complete_cases)} ({int(first.adj_events)})' if first.adj_complete_cases else 'not fit'
        lines.append(f'| {name} | {first.eligible} | {first.events} | {adj_on} | {first.covariates or "none"} | '
                     f'{len(sig)}: {", ".join(sig) or "none"} | {len(adj)}: {", ".join(adj) or "none"} |')
    modules = focus or list(table.module.unique())
    lines += ['', '## Hazard ratio per SD of module score (95% CI)', '',
              '| Module | Endpoint | Unadjusted | Adjusted | Events, high vs low score |', '|---|---|---|---|---|']
    for module in modules:
        for _, r in table[table.module == module].iterrows():
            label = f'{module} · {labels[module]}' if module in labels else module
            lines.append(f'| {label} | {r.endpoint} | {fmt(r.hazard_ratio_per_sd, r.hr_ci_low, r.hr_ci_high, r.q_value)} | '
                         f'{fmt(r.adj_hazard_ratio_per_sd, r.adj_hr_ci_low, r.adj_hr_ci_high, r.adj_q_value)} | '
                         f'{r.events_high_score} vs {r.events_low_score} |')
    lines += ['', 'HR > 1: higher score, higher risk. q = Benjamini–Hochberg across modules within each endpoint and model; '
              'n.s. = q >= 0.05. Both endpoints use the same snapshot and the same PCA scores.', '']
    return '\n'.join(lines)


def km_figure(scores, clinical, table, endpoints, modules, labels, path: Path) -> None:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from lifelines import KaplanMeierFitter
    from matplotlib.lines import Line2D

    high_color, low_color, ink, secondary, grid = '#0B7A6C', '#9A9A9A', '#000000', '#414141', '#E6E6E6'
    clinical = clinical.reindex(scores.index)
    fig, axes = plt.subplots(len(endpoints), len(modules), figsize=(4 * len(modules), 3.6 * len(endpoints)),
                             sharex=True, squeeze=False, facecolor='white')
    lowest = 1.0
    for i, name in enumerate(endpoints):
        eligible, months, event = endpoint_data(clinical, name)
        for j, module in enumerate(modules):
            ax, score = axes[i, j], scores[module]
            use = eligible & score.notna().to_numpy()
            high = (score[use] > score[use].median()).to_numpy()
            years, ev = months[use] / 12, event[use]
            for mask, color, style in ((high, high_color, '-'), (~high, low_color, '--')):
                curve = KaplanMeierFitter().fit(years[mask], ev[mask]).survival_function_.iloc[:, 0]
                lowest = min(lowest, float(curve.min()))
                ax.step(curve.index, curve.values, where='post', color=color, lw=2, ls=style, zorder=3)
            r = table[(table.endpoint == name) & (table.module == module)].iloc[0]
            title = f'{module} · {labels[module]}' if module in labels else module
            ax.text(0, 1.13, title, transform=ax.transAxes, color=ink, fontsize=11, fontweight='bold', va='bottom')
            ax.text(0, 1.03, f'{name}: HR {r.hazard_ratio_per_sd:.2f} per SD ({r.hr_ci_low:.2f}–{r.hr_ci_high:.2f})'
                    + (f', q = {r.q_value:.3f}' if r.q_value < 0.05 else ', n.s.'),
                    transform=ax.transAxes, color=secondary, fontsize=9, va='bottom')
            ax.text(0.03, 0.05, f'Events, high score: {r.events_high_score} of {int(high.sum())}\n'
                                f'Events, low score: {r.events_low_score} of {int((~high).sum())}',
                    transform=ax.transAxes, color=secondary, fontsize=8.5, va='bottom')
            ax.grid(axis='y', color=grid, lw=0.8)
            ax.set_axisbelow(True)
            for side in ('top', 'right'):
                ax.spines[side].set_visible(False)
            ax.tick_params(colors=secondary, labelsize=9)
            if j == 0:
                ax.set_ylabel(f'Free of {name}', color=ink)
            if i == len(endpoints) - 1:
                ax.set_xlabel('Years of follow-up', color=secondary)
    floor = max(0.0, np.floor((lowest - 0.15) * 10) / 10)
    for ax in axes.flat:
        ax.set_ylim(floor, 1.02)
    fig.legend([Line2D([], [], color=high_color, lw=2), Line2D([], [], color=low_color, lw=2, ls='--')],
               ['Module score above median', 'Module score below median'], loc='upper left',
               bbox_to_anchor=(0.003, 0.965), ncol=2, frameon=False, fontsize=9.5)
    fig.suptitle(f'{table.dataset.iloc[0]}: ' + ' and '.join(
        f'{n} ({int(table[table.endpoint == n].events.iloc[0])} events)' for n in endpoints)
        + ', split at the median module score', x=0.01, ha='left', color=ink, fontsize=12, fontweight='bold')
    fig.text(0.01, 0.005, f'Y axis starts at {floor:.1f}. HR per 1 SD of PCA score (Cox, unadjusted). '
             'Same snapshot and PCA scores for every endpoint.', color=secondary, fontsize=8.5)
    fig.tight_layout(rect=(0, 0.03, 1, 0.92), w_pad=3, h_pad=4)
    fig.savefig(path, dpi=200, facecolor='white')
    plt.close(fig)


def load_labels(path: Path | None) -> dict:
    if path is None or not path.is_file():
        return {}
    info = pd.read_csv(path)
    return dict(zip(info.module, info.annotation)) if {'module', 'annotation'} <= set(info.columns) else {}


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--scores', type=Path, required=True, help='<cohort>_scores.csv from pca_all_cohorts or module-scores')
    parser.add_argument('--processed', type=Path, required=True, help='Processed snapshot folder (clinical.csv)')
    parser.add_argument('--endpoint', action='append', required=True, help='Endpoint prefix, e.g. bcr (repeatable)')
    parser.add_argument('--module', action='append', default=[], help='Module to report and plot (repeatable)')
    parser.add_argument('--module-info', type=Path, default=Path('modules/camplab_modules_info.csv'))
    parser.add_argument('--output-dir', type=Path, required=True)
    args = parser.parse_args(argv)

    scores = pd.read_csv(args.scores, index_col=0)
    clinical = pd.read_csv(args.processed / 'clinical.csv', low_memory=False).set_index('sample_id')
    missing = [m for m in args.module if m not in scores.columns]
    if missing:
        parser.error(f'module(s) not scored in {args.scores.name}: {missing}')
    dataset = args.processed.name
    labels = load_labels(args.module_info)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        table = compare(scores, clinical, dataset, args.endpoint)

    args.output_dir.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.output_dir / 'comparison.csv', index=False)
    report = markdown(table, args.module, labels)
    (args.output_dir / 'summary.md').write_text(report, encoding='utf-8')
    written = ['comparison.csv', 'summary.md']
    if args.module:
        km_figure(scores, clinical, table, args.endpoint, args.module, labels, args.output_dir / 'km.png')
        written.append('km.png')
    print(report)
    print(f'Wrote {", ".join(written)} to {args.output_dir}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
