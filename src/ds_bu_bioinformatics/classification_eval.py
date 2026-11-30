"""Metastasis classification test on Erho (GSE46691): do atlas modules separate cases from controls?

Erho has yes/no metastasis labels (212 / 545) but no follow-up times, and was sampled as a nested case-control
study, so survival models are not valid. This script instead scores each feature set by the cross-validated
area under the ROC curve (AUC; 0.5 = chance) of an L2-penalized logistic regression, with the penalty chosen
by inner cross-validation on the training fold only. Repeated, label-stratified 5-fold CV; the same folds are
used for every feature set so differences from the Gleason baseline are paired.

Feature sets
  gleason           the only clinical variable Erho records
  modules_pca       PC1 module scores computed here from the processed expression (module_scores functions)
  modules_gsva      the shared CampLab GSVA scores for erho-v1 (--gsva-scores), if given
  genes             the N most variable genes (unsupervised)
  modules_*+gleason modules plus Gleason
  modules_pca_shuffled  sanity check: same features, labels permuted; must score about 0.5

Not included: the Decipher gene-set score. Its gene directions were learned from this very cohort
(modules/README.md), so using it here would be circular.

Caveats printed with the results: controls in a nested case-control design may be matched on clinical
variables (which would depress the Gleason baseline), and AUC from a design that enriches cases says nothing
about absolute risk. Treat the result as discrimination only.
"""
from __future__ import annotations

import argparse
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from ds_bu_bioinformatics.module_scores import MIN_GENES, load_dataset, load_modules, module_matrix, pca_score
from ds_bu_bioinformatics.prediction_eval import folds, gene_features

C_GRID = (0.001, 0.01, 0.1, 1.0)


def pca_module_scores(processed: Path, modules_path: Path):
    expression, genes, clinical, _, _ = load_dataset(processed)
    scores = {}
    for module, symbols in load_modules(modules_path).items():
        matrix = module_matrix(expression, genes, symbols)
        if len(matrix) >= MIN_GENES:
            scores[module] = pca_score(matrix)[0]
    return pd.DataFrame(scores), expression, genes, clinical


def _require_sklearn():
    try:
        import sklearn  # noqa: F401
    except ImportError as error:   # scikit-learn is not in the lockfile; it comes with scikit-survival
        raise SystemExit('classification_eval needs scikit-learn: run with `uv run --with scikit-survival ...`') from error


def _auc(y, score) -> float:
    from sklearn.metrics import roc_auc_score
    return float(roc_auc_score(y, score))


def _fit_predict(train_x: pd.DataFrame, train_y, test_x: pd.DataFrame, seed: int) -> np.ndarray:
    _require_sklearn()
    from sklearn.linear_model import LogisticRegression
    mean, sd = train_x.mean(), train_x.std(ddof=1).replace(0, 1.0)
    a, b = (train_x - mean) / sd, (test_x - mean) / sd
    inner = folds(train_y, 3, np.random.default_rng(seed))
    best_c, best = C_GRID[0], -np.inf
    for c in C_GRID:
        scores = []
        for f in range(3):
            tr, va = inner != f, inner == f
            model = LogisticRegression(C=c, max_iter=2000).fit(a[tr], train_y[tr])
            scores.append(_auc(train_y[va], model.decision_function(a[va])))
        if np.mean(scores) > best:
            best_c, best = c, float(np.mean(scores))
    return LogisticRegression(C=best_c, max_iter=2000).fit(a, train_y).decision_function(b)


def cross_validate(features: pd.DataFrame, y: np.ndarray, repeats: int, seed: int) -> list[float]:
    out = []
    for r in range(repeats):
        label = folds(y, 5, np.random.default_rng(seed + r))
        per_fold = []
        for f in range(5):
            tr, te = label != f, label == f
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                per_fold.append(_auc(y[te], _fit_predict(features[tr], y[tr], features[te], seed + r)))
        out.append(float(np.mean(per_fold)))
    return out


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--processed', type=Path, default=Path('data/processed/erho-v1'))
    parser.add_argument('--modules', type=Path, default=Path('modules/camplab_modules.csv'))
    parser.add_argument('--gsva-scores', type=Path, help='erho-v1_gsva_scores.csv (optional)')
    parser.add_argument('--top-genes', type=int, default=200)
    parser.add_argument('--repeats', type=int, default=10)
    parser.add_argument('--seed', type=int, default=0)
    parser.add_argument('--output-dir', type=Path, default=Path('data/analysis/erho_classification'))
    args = parser.parse_args(argv)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    pca, expression, genes, clinical = pca_module_scores(args.processed, args.modules)
    pca.index = expression.columns
    y = clinical.set_index('sample_id').loc[expression.columns, 'metastasis_event'].to_numpy(int)
    gleason = clinical.set_index('sample_id').loc[expression.columns, ['geo__gleason_score']].astype(float)
    gleason.columns = ['gleason']
    gleason = gleason.reset_index(drop=True)
    sets = {'gleason': gleason, 'modules_pca': pca.reset_index(drop=True),
            'genes': gene_features(expression, genes, args.top_genes).reset_index(drop=True)}
    sets['modules_pca+gleason'] = pd.concat([sets['modules_pca'], gleason], axis=1)
    if args.gsva_scores:
        gsva = pd.read_csv(args.gsva_scores, index_col=0).loc[expression.columns]
        gsva = gsva.loc[:, gsva.notna().all()].reset_index(drop=True)
        sets['modules_gsva'] = gsva
        sets['modules_gsva+gleason'] = pd.concat([gsva, gleason], axis=1)
    shuffled = np.random.default_rng(123).permutation(y)

    rows = []
    for label, features in sets.items():
        print(f'{label}: {features.shape[1]} features', flush=True)
        for r, v in enumerate(cross_validate(features, y, args.repeats, args.seed)):
            rows.append({'feature_set': label, 'n_features': features.shape[1], 'repeat': r, 'auc': v})
    for r, v in enumerate(cross_validate(sets['modules_pca'], shuffled, args.repeats, args.seed)):
        rows.append({'feature_set': 'modules_pca_shuffled_labels', 'n_features': sets['modules_pca'].shape[1], 'repeat': r, 'auc': v})
    results = pd.DataFrame(rows)
    base = results[results.feature_set == 'gleason'].set_index('repeat').auc
    summary = []
    for label, g in results.groupby('feature_set', sort=False):
        a = g.set_index('repeat').auc
        summary.append({'feature_set': label, 'n_features': int(g.n_features.iloc[0]), 'auc_mean': a.mean(), 'auc_sd': a.std(ddof=1),
                        'delta_vs_gleason': (a - base).mean() if label != 'gleason' else np.nan})
    summary = pd.DataFrame(summary)
    results.to_csv(args.output_dir / 'cv_results.csv', index=False, float_format='%.5g')
    summary.to_csv(args.output_dir / 'summary.csv', index=False, float_format='%.5g')
    lines = [f'Erho (GSE46691): {len(y)} patients, {int(y.sum())} with metastasis, {int((1 - y).sum())} without. '
             f'Repeated 5-fold CV, {args.repeats} repeats.', '',
             '| Feature set | Features | AUC (mean ± SD) | Δ vs Gleason |', '|---|---:|---|---:|']
    for r in summary.itertuples():
        delta = '' if pd.isna(r.delta_vs_gleason) else f'{r.delta_vs_gleason:+.3f}'
        lines.append(f'| {r.feature_set} | {r.n_features} | {r.auc_mean:.3f} ± {r.auc_sd:.3f} | {delta} |')
    lines += ['', 'Nested case-control design: controls may be matched on clinical variables and case fraction is enriched;',
              'AUC measures discrimination only. Decipher is excluded (its directions were learned in this cohort).']
    (args.output_dir / 'summary.md').write_text('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
