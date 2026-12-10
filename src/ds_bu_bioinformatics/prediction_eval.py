"""Prediction-model testing: do atlas module scores predict outcome better than genes or clinical variables?

For every cohort, each feature set is fitted with a ridge-penalized Cox model and scored by the
concordance index (C-index) on held-out folds of repeated, event-stratified K-fold cross-validation.
The same folds are used for every feature set, so differences from the clinical baseline are paired.

Feature sets (per cohort):
  clinical          age, Gleason grade group, T3+ (whichever the cohort records)
  modules           PC1 module scores (module_scores.py), standardized within the cohort
  genes             the N most variable genes (unsupervised, so there is no outcome leakage)
  modules+clinical  both of the above
  decipher          signed Decipher gene-set score (decipher.py), when its input files are present

The penalty is chosen by an inner cross-validation on the training fold only. Each cohort keeps its own
endpoint (PFI, DFS, BCR, PCSM, metastasis); results are compared within a cohort, never pooled.
A leave-one-cohort-out test additionally trains the module model on the other cohorts (stratified by
cohort) and tests it on the held-out cohort's own endpoint. Cohorts sharing patients should not be used
as each other's training/test pair; see docs on cohort overlap.

Outputs: cv_results.csv (one row per cohort x feature set x repeat), summary.csv, loco.csv, summary.md.
"""
from __future__ import annotations

import argparse
import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from ds_bu_bioinformatics.decipher import load_gene_set, score_cohort as decipher_score
from ds_bu_bioinformatics.module_scores import endpoint, load_dataset

PENALTIES = (0.01, 0.1, 1.0, 10.0)
MIN_EVENTS = 10


# ----------------------------------------------------------------------------------------- features
# Clinical columns per cohort (checked against the processed clinical.csv files on 2026-11-29).
# age, Gleason (total score) and a stage column used for the pT3+ flag. Belfast has only clinical (biopsy)
# T stage, Sboner records no per-patient stage; a missing entry simply drops that covariate.
CLINICAL_COLUMNS = {
    'belfast': {'age': 'geo__patient_age_years', 'gleason': 'geo__gleason_grade', 'stage': 'geo__t_stage'},
    'cambridge': {'age': 'geo__age_at_diag', 'gleason': 'geo__tumour_gleason', 'stage': 'geo__pathology_stage'},
    'long': {'age': 'fpkm__age', 'gleason': 'fpkm__tgleason', 'stage': 'geo__pstage'},
    'mortensen': {'age': 'geo__age', 'gleason': 'geo__gleason_grade', 'stage': 'geo__t_stage'},
    'stockholm': {'gleason': 'geo__tumour_gleason', 'stage': 'geo__pathology_stage'},
    'taylor': {'gleason': 'sample__GLEASON_SCORE', 'stage': 'pathological_stage'},
    'tcga': {'age': 'age', 'gleason': 'gleason_score', 'stage': 'path_t_group'},
    'sboner': {'age': 'age', 'gleason': 'gleason_score'},
}


def _gleason_total(value):
    match = re.match(r'\s*(\d+)', str(value))
    return float(match.group(1)) if match else np.nan


def _t_stage(value):
    match = re.search(r'T([0-4])', str(value).upper())
    return float(match.group(1)) if match else np.nan


def clinical_features(clinical: pd.DataFrame, dataset: str) -> tuple[pd.DataFrame, list[str]]:
    """Age, Gleason grade group (<=6, 7, >=8 as 0/1/2) and T3+ flag for a cohort. Missing stays missing."""
    mapping = next((v for k, v in CLINICAL_COLUMNS.items() if dataset.startswith(k)), {})
    out, notes = {}, []
    if 'age' in mapping:
        out['age'] = pd.to_numeric(clinical[mapping['age']], errors='coerce')
        notes.append(f'age<-{mapping["age"]}')
    if 'gleason' in mapping:
        total = clinical[mapping['gleason']].map(_gleason_total)
        out['gleason_group'] = total.map(lambda g: np.nan if pd.isna(g) else (0.0 if g <= 6 else 1.0 if g == 7 else 2.0))
        notes.append(f'gleason<-{mapping["gleason"]}')
    if 'stage' in mapping:
        t = clinical[mapping['stage']].map(_t_stage)
        out['t3_plus'] = t.map(lambda v: np.nan if pd.isna(v) else float(v >= 3))
        notes.append(f't3+<-{mapping["stage"]}')
    return pd.DataFrame(out, index=clinical.index), notes


def gene_features(expression: pd.DataFrame, genes: pd.DataFrame, top: int = 200) -> pd.DataFrame:
    """Samples x the `top` most variable genes, one feature per symbol (highest mean). Unsupervised."""
    keep = genes.dropna(subset=['gene_symbol']).copy()
    keep['mean'] = expression.loc[keep.feature_id].mean(axis=1).to_numpy()
    keep = keep.sort_values(['gene_symbol', 'mean'], ascending=[True, False]).drop_duplicates('gene_symbol')
    matrix = expression.loc[keep.feature_id]
    variance = matrix.var(axis=1, ddof=1)
    best = variance.sort_values(ascending=False).head(top).index
    out = matrix.loc[best].T
    out.columns = keep.set_index('feature_id').loc[best, 'gene_symbol'].tolist()
    return out


# ------------------------------------------------------------------------------------------ models
def _standardize(train: pd.DataFrame, test: pd.DataFrame):
    mean, sd = train.mean(), train.std(ddof=1).replace(0, 1.0)
    return (train - mean) / sd, (test - mean) / sd


def _fit(frame: pd.DataFrame, penalizer: float, strata=None):
    from lifelines import CoxPHFitter
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        return CoxPHFitter(penalizer=penalizer, l1_ratio=0.0).fit(
            frame, duration_col='months', event_col='event', strata=strata)


def _cindex(months, event, risk) -> float:
    from lifelines.utils import concordance_index
    return float(concordance_index(months, -np.asarray(risk), event))


def folds(event: np.ndarray, k: int, rng: np.random.Generator) -> np.ndarray:
    """Event-stratified fold labels 0..k-1."""
    label = np.empty(len(event), dtype=int)
    for value in (0, 1):
        idx = np.flatnonzero(event == value)
        rng.shuffle(idx)
        label[idx] = np.arange(len(idx)) % k
    return label


MODELS = ('ridge', 'lasso', 'rsf', 'gbm')


def _frame(x: pd.DataFrame, t, e) -> pd.DataFrame:
    return pd.concat([x.reset_index(drop=True), pd.DataFrame({'months': np.asarray(t, float), 'event': np.asarray(e, float)})], axis=1)


def screen_features(train_x: pd.DataFrame, train_t, train_e, keep: int, protect=()) -> list[str]:
    """In-fold univariate screen: keep the `keep` features whose own C-index is furthest from 0.5.

    Done on the training fold only (Mansur's report asks for exactly this: re-run screening inside each
    training fold). Columns in `protect` (clinical covariates) are always kept."""
    from lifelines.utils import concordance_index
    free = [c for c in train_x.columns if c not in protect]
    if keep <= 0 or len(free) <= keep:
        return list(train_x.columns)
    strength = {c: abs(concordance_index(train_t, train_x[c].to_numpy(), train_e) - 0.5) for c in free}
    best = sorted(strength, key=strength.get, reverse=True)[:keep]
    return [c for c in train_x.columns if c in protect or c in best]


def _surv(t, e):
    from sksurv.util import Surv
    return Surv.from_arrays(np.asarray(e, bool), np.asarray(t, float))


def _ridge_risk(train_x, train_t, train_e, test_x, inner_k, seed) -> np.ndarray:
    """Ridge Cox; the penalty is chosen by inner CV on the training data."""
    best, best_score = PENALTIES[-1], -np.inf
    if train_e.sum() >= 2 * inner_k:
        inner = folds(train_e, inner_k, np.random.default_rng(seed))
        for penalty in PENALTIES:
            scores = []
            for f in range(inner_k):
                tr, va = inner != f, inner == f
                if train_e[va].sum() < 2:
                    continue
                a, b = _standardize(train_x[tr], train_x[va])
                try:
                    model = _fit(_frame(a, train_t[tr], train_e[tr]), penalty)
                    scores.append(_cindex(train_t[va], train_e[va], model.predict_partial_hazard(b)))
                except Exception:
                    continue
            if scores and np.mean(scores) > best_score:
                best, best_score = penalty, float(np.mean(scores))
    model = _fit(_frame(train_x, train_t, train_e), best)
    return np.asarray(model.predict_partial_hazard(test_x))


def _lasso_risk(train_x, train_t, train_e, test_x, inner_k, seed) -> np.ndarray:
    """L1-penalized Cox (glmnet-style path); the penalty is chosen by inner CV on the training data."""
    from sksurv.linear_model import CoxnetSurvivalAnalysis
    y = _surv(train_t, train_e)
    path = CoxnetSurvivalAnalysis(l1_ratio=1.0, n_alphas=25, alpha_min_ratio=0.05, fit_baseline_model=False)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        alphas = path.fit(train_x.to_numpy(), y).alphas_
    best_alpha, best_score = alphas[len(alphas) // 2], -np.inf
    inner = folds(train_e, inner_k, np.random.default_rng(seed))
    scores = {a: [] for a in alphas}
    for f in range(inner_k):
        tr, va = inner != f, inner == f
        if train_e[va].sum() < 2:
            continue
        a_x, b_x = _standardize(train_x[tr], train_x[va])
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            model = CoxnetSurvivalAnalysis(l1_ratio=1.0, alphas=alphas, fit_baseline_model=False)
            model.fit(a_x.to_numpy(), _surv(train_t[tr], train_e[tr]))
        for a in alphas:
            risk = model.predict(b_x.to_numpy(), alpha=a)
            if np.ptp(risk) > 0:
                scores[a].append(_cindex(train_t[va], train_e[va], risk))
    for a, v in scores.items():
        if v and np.mean(v) > best_score:
            best_alpha, best_score = a, float(np.mean(v))
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        model = CoxnetSurvivalAnalysis(l1_ratio=1.0, alphas=[best_alpha], fit_baseline_model=False)
        model.fit(train_x.to_numpy(), y)
    return np.asarray(model.predict(test_x.to_numpy()))


def _forest_risk(train_x, train_t, train_e, test_x, seed, kind) -> np.ndarray:
    """Random survival forest / gradient-boosted survival model with fixed, conservative settings."""
    from sksurv.ensemble import GradientBoostingSurvivalAnalysis, RandomSurvivalForest
    y = _surv(train_t, train_e)
    if kind == 'rsf':
        model = RandomSurvivalForest(n_estimators=150, min_samples_leaf=8, max_features='sqrt', n_jobs=4, random_state=seed)
    else:
        model = GradientBoostingSurvivalAnalysis(n_estimators=80, learning_rate=0.05, max_depth=2, subsample=0.7,
                                                 min_samples_leaf=8, random_state=seed)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        model.fit(train_x.to_numpy(), y)
        return np.asarray(model.predict(test_x.to_numpy()))


def fit_predict(train_x, train_t, train_e, test_x, inner_k=3, seed=0, model='ridge', screen=0, protect=()) -> np.ndarray:
    """Fit `model` on the training fold and return risk scores for the test fold (higher = earlier event)."""
    if screen:
        cols = screen_features(train_x, train_t, train_e, screen, protect)
        train_x, test_x = train_x[cols], test_x[cols]
    train_x, test_x = _standardize(train_x, test_x)
    if model == 'ridge':
        return _ridge_risk(train_x, train_t, train_e, test_x, inner_k, seed)
    if model == 'lasso':
        return _lasso_risk(train_x, train_t, train_e, test_x, inner_k, seed)
    return _forest_risk(train_x, train_t, train_e, test_x, seed, model)


def cross_validate(features: pd.DataFrame, months, event, repeats=5, k=5, seed=0, model='ridge', screen=0, protect=()) -> list[float]:
    """Mean held-out C-index over the k folds, one value per repeat (same splits for every feature set)."""
    months, event = np.asarray(months, float), np.asarray(event, float)
    values = []
    for r in range(repeats):
        label = folds(event, k, np.random.default_rng(seed + r))
        per_fold = []
        for f in range(k):
            tr, te = label != f, label == f
            if event[te].sum() < 1 or event[tr].sum() < 5:
                continue
            try:
                risk = fit_predict(features[tr], months[tr], event[tr], features[te], seed=seed + r,
                                   model=model, screen=screen, protect=protect)
                per_fold.append(_cindex(months[te], event[te], risk))
            except Exception as error:   # e.g. a degenerate fold; recorded as missing, never silently zero
                print(f'  fold skipped ({type(error).__name__}: {str(error)[:60]})', flush=True)
        values.append(float(np.mean(per_fold)) if per_fold else np.nan)
    return values


# ------------------------------------------------------------------------------------------ driver
# Biology groups, defined from the atlas annotation labels (modules/camplab_modules_info.csv) before any outcome was
# inspected. Each group score is the mean of its modules' scores, so a handful of features replaces ~114.
BIOLOGY_GROUPS = {
    'proliferation': {'DNA replication', 'Cycling kinase'},
    'ar_pathway': {'AR pathway'},
    'luminal_secretory': {'Luminal', 'Luminal/Secretory', 'Secretory'},
    'stress': {'Stress Respose', 'Heatshock', 'ER stress and modifications', 'Glutathione'},
    'stroma_emt': {'Stromal Remodelling', 'ECM', 'EMT'},
    'immune': {'MHC Class I', 'MHC Class II', 'cytokine', 'Interfron', 'Hematopoietic differentiation', 'PD-1 Regulation'},
}


def group_scores(modules: pd.DataFrame, info: pd.DataFrame) -> pd.DataFrame:
    labels = info.set_index('module').annotation
    out = {}
    for group, names in BIOLOGY_GROUPS.items():
        members = [m for m in modules.columns if labels.get(m) in names]
        if members:
            out[group] = modules[members].mean(axis=1)
    return pd.DataFrame(out, index=modules.index)


def load_cohort(processed: Path, scores_dir: Path, top_genes: int, gene_set=None, endpoint_name=None, module_subset=None, module_info=None):
    expression, genes, clinical, metadata, _ = load_dataset(processed)
    name, event, months, eligible = endpoint(clinical, metadata, processed.name)
    if endpoint_name and endpoint_name != name:   # e.g. Belfast: metastasis instead of the default BCR
        name = endpoint_name
        event = pd.to_numeric(clinical[f'{name}_event'], errors='coerce')
        months = pd.to_numeric(clinical[f'{name}_months'], errors='coerce')
        eligible = clinical[f'{name}_eligible'].map(lambda v: v in {True, 'True', 'true', 1}).to_numpy(dtype=bool)
    keep = eligible & event.notna().to_numpy() & months.notna().to_numpy()
    scores = pd.read_csv(scores_dir / f'{processed.name}_scores.csv', index_col=0)
    scores = scores.loc[:, scores.notna().all()]
    if module_subset:   # prespecified modules (chosen before looking at any result), those scorable in this cohort
        scores = scores[[m for m in module_subset if m in scores.columns]]
    cohort = {
        'name': processed.name, 'endpoint': name,
        'months': months[keep].to_numpy(float), 'event': event[keep].to_numpy(float),
        'ids': clinical.sample_id[keep].tolist(),
    }
    cohort['modules'] = scores.loc[cohort['ids']].reset_index(drop=True)
    if module_info is not None:
        cohort['groups'] = group_scores(cohort['modules'], module_info)
    cohort['genes'] = gene_features(expression, genes, top_genes).loc[cohort['ids']].reset_index(drop=True)
    if gene_set is not None:
        # Direction of each gene was learned in Erho (GSE46691), not in these cohorts: no outcome leakage.
        scores_d, _ = decipher_score(processed, gene_set)
        cohort['decipher'] = scores_d[['decipher_signed']].loc[cohort['ids']].reset_index(drop=True)
    clin, notes = clinical_features(clinical[keep].reset_index(drop=True), processed.name)
    cohort['clinical'], cohort['clinical_notes'] = clin, notes
    return cohort


def evaluate_cohort(cohort: dict, repeats: int, k: int, seed: int, model='ridge', screen=0) -> pd.DataFrame:
    sets = {'modules': cohort['modules'], 'genes': cohort['genes']}
    if 'decipher' in cohort:
        sets['decipher'] = cohort['decipher']
    if 'groups' in cohort:
        sets['groups'] = cohort['groups']
    clin = cohort['clinical']
    complete = clin.notna().all(axis=1) if clin.shape[1] else pd.Series(True, index=cohort['modules'].index)
    mask = complete.to_numpy()
    if clin.shape[1]:
        sets['clinical'] = clin
        sets['modules+clinical'] = pd.concat([cohort['modules'], clin], axis=1)
        if 'groups' in cohort:
            sets['groups+clinical'] = pd.concat([cohort['groups'], clin], axis=1)
        if 'decipher' in cohort:
            sets['decipher+clinical'] = pd.concat([cohort['decipher'], clin], axis=1)
    rows = []
    for label, features in sets.items():
        # Every set is scored on the same patients (those with complete clinical data) so deltas are paired.
        x = features[mask].reset_index(drop=True)
        protect = tuple(c for c in x.columns if c in clin.columns)   # clinical covariates are never screened out
        use_screen = screen if label.startswith('modules') or label == 'genes' else 0
        values = cross_validate(x, cohort['months'][mask], cohort['event'][mask], repeats, k, seed,
                                model=model, screen=use_screen, protect=protect)
        for r, v in enumerate(values):
            rows.append({'dataset': cohort['name'], 'endpoint': cohort['endpoint'], 'feature_set': label,
                         'n_features': x.shape[1], 'n': int(mask.sum()), 'events': int(cohort['event'][mask].sum()),
                         'repeat': r, 'c_index': v, 'model': model, 'screen': screen})
    return pd.DataFrame(rows)


def leave_one_cohort_out(cohorts: list[dict], penalty: float = 1.0) -> pd.DataFrame:
    """Train the module model on the other cohorts (stratified by cohort), test on the held-out cohort."""
    shared = set.intersection(*(set(c['modules'].columns) for c in cohorts))
    shared = sorted(shared)
    rows = []
    for held in cohorts:
        train = [c for c in cohorts if c['name'] != held['name']]
        frame = pd.concat([c['modules'][shared].assign(months=c['months'], event=c['event'], cohort=c['name'])
                           for c in train], ignore_index=True)
        x = frame[shared]
        mean, sd = x.mean(), x.std(ddof=1).replace(0, 1.0)
        frame[shared] = (x - mean) / sd
        model = _fit_strata(frame, penalty)
        test = (held['modules'][shared] - mean) / sd
        risk = model.predict_partial_hazard(test)
        rows.append({'held_out': held['name'], 'endpoint': held['endpoint'], 'n': len(test),
                     'events': int(held['event'].sum()), 'n_modules': len(shared),
                     'c_index': _cindex(held['months'], held['event'], risk)})
    return pd.DataFrame(rows)


def leave_one_cohort_out_paired(cohorts: list[dict], penalty: float = 1.0) -> pd.DataFrame:
    """LOCO with a clinical-only baseline: train on the other cohorts (stratified by cohort), test on the held-out one.

    Clinical = the covariates recorded in every cohort (in practice Gleason group). All three feature sets are
    fitted and scored on the same patients (complete clinical data) so the differences are paired.
    """
    modules = sorted(set.intersection(*(set(c['modules'].columns) for c in cohorts)))
    clinical = sorted(set.intersection(*(set(c['clinical'].columns) for c in cohorts)))
    if not clinical:
        return pd.DataFrame()
    sets = {'clinical': clinical, 'modules': modules, 'modules+clinical': modules + clinical}
    groups = sorted(set.intersection(*(set(c['groups'].columns) for c in cohorts))) if all('groups' in c for c in cohorts) else []
    if groups:
        sets.update({'groups': groups, 'groups+clinical': groups + clinical})
    rows = []
    for held in cohorts:
        train = [c for c in cohorts if c['name'] != held['name']]

        def table(c):
            return pd.concat([c['modules'][modules], c['clinical'][clinical]] + ([c['groups'][groups]] if groups else []), axis=1).assign(
                months=c['months'], event=c['event'], cohort=c['name'])
        frame = pd.concat([table(c) for c in train], ignore_index=True).dropna()
        test = table(held).dropna()
        for label, cols in sets.items():
            mean, sd = frame[cols].mean(), frame[cols].std(ddof=1).replace(0, 1.0)
            fit = frame.copy()
            fit[cols] = (fit[cols] - mean) / sd
            model = _fit_strata(fit[cols + ['months', 'event', 'cohort']], penalty)
            risk = model.predict_partial_hazard((test[cols] - mean) / sd)
            rows.append({'held_out': held['name'], 'endpoint': held['endpoint'], 'feature_set': label,
                         'n': len(test), 'events': int(test.event.sum()), 'n_features': len(cols),
                         'c_index': _cindex(test.months.to_numpy(), test.event.to_numpy(), risk)})
    out = pd.DataFrame(rows)
    base = out[out.feature_set == 'clinical'].set_index('held_out').c_index
    out['delta_vs_clinical'] = out.c_index - out.held_out.map(base)
    out.loc[out.feature_set == 'clinical', 'delta_vs_clinical'] = np.nan
    return out


def _fit_strata(frame: pd.DataFrame, penalizer: float):
    from lifelines import CoxPHFitter
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        return CoxPHFitter(penalizer=penalizer, l1_ratio=0.0).fit(
            frame, duration_col='months', event_col='event', strata=['cohort'])


def summarize(results: pd.DataFrame) -> pd.DataFrame:
    base = results[results.feature_set == 'clinical'].set_index(['dataset', 'repeat']).c_index
    rows = []
    for (dataset, label), group in results.groupby(['dataset', 'feature_set'], sort=False):
        c = group.set_index('repeat').c_index
        delta = (c - base.loc[dataset].reindex(c.index)) if dataset in base.index.get_level_values(0) else pd.Series(dtype=float)
        rows.append({'dataset': dataset, 'endpoint': group.endpoint.iloc[0], 'feature_set': label,
                     'n': int(group.n.iloc[0]), 'events': int(group.events.iloc[0]),
                     'n_features': int(group.n_features.iloc[0]), 'c_index_mean': c.mean(), 'c_index_sd': c.std(ddof=1),
                     'delta_vs_clinical': delta.mean() if len(delta) and label != 'clinical' else np.nan,
                     'low_events': bool(group.events.iloc[0] < 30)})
    return pd.DataFrame(rows)


def markdown(summary: pd.DataFrame, loco: pd.DataFrame) -> str:
    lines = ['| Cohort | Endpoint (n, events) | Feature set | Features | C-index (mean ± SD) | Δ vs clinical |',
             '|---|---|---|---:|---|---:|']
    for r in summary.itertuples():
        delta = '' if pd.isna(r.delta_vs_clinical) else f'{r.delta_vs_clinical:+.3f}'
        flag = ' ⚠' if r.low_events else ''
        lines.append(f'| {r.dataset} | {r.endpoint.upper()} ({r.n}, {r.events}){flag} | {r.feature_set} | {r.n_features} | '
                     f'{r.c_index_mean:.3f} ± {r.c_index_sd:.3f} | {delta} |')
    text = '\n'.join(lines) + '\n\n⚠ = fewer than 30 events; estimates are unstable.\n'
    if len(loco):
        text += '\n### Leave-one-cohort-out (module model)\n\n| Held-out cohort | Endpoint | n | Events | Modules | C-index |\n|---|---|---:|---:|---:|---:|\n'
        for r in loco.itertuples():
            text += f'| {r.held_out} | {r.endpoint.upper()} | {r.n} | {r.events} | {r.n_modules} | {r.c_index:.3f} |\n'
    return text


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--data-dir', type=Path, default=Path('data'))
    parser.add_argument('--scores-dir', type=Path, required=True, help='module-scores output (<snapshot>_scores.csv)')
    parser.add_argument('--snapshot', action='append', help='Cohort snapshot (repeatable); default: all with scores')
    parser.add_argument('--endpoint', action='append', default=[], metavar='SNAPSHOT=ENDPOINT',
                        help='Use a non-default endpoint for a cohort, e.g. belfast-v1=metastasis (repeatable)')
    parser.add_argument('--modules-subset', default='', help='Comma-separated module IDs to use, e.g. L12,L156,L60')
    parser.add_argument('--module-info', type=Path, default=Path('modules/camplab_modules_info.csv'),
                        help='Module annotation table used to build biology-group scores; skipped if missing')
    parser.add_argument('--top-genes', type=int, default=200)
    parser.add_argument('--decipher-gene-set', type=Path, default=Path('modules/decipher_erho2013.csv'),
                        help='Decipher comparison gene set; pass an empty path to skip')
    parser.add_argument('--model', choices=MODELS, default='ridge',
                        help='ridge/lasso Cox, random survival forest (rsf) or gradient boosting (gbm); rsf/gbm need scikit-survival')
    parser.add_argument('--screen', type=int, default=0, metavar='K',
                        help='Keep the K strongest modules/genes by in-fold univariate C-index (0 = off)')
    parser.add_argument('--repeats', type=int, default=5)
    parser.add_argument('--folds', type=int, default=5)
    parser.add_argument('--seed', type=int, default=0)
    parser.add_argument('--output-dir', type=Path)
    args = parser.parse_args(argv)
    root = args.data_dir / 'processed'
    names = args.snapshot or sorted(p.name[:-len('_scores.csv')] for p in args.scores_dir.glob('*_scores.csv'))
    output = args.output_dir or args.data_dir / 'analysis' / 'prediction'
    output.mkdir(parents=True, exist_ok=True)
    overrides = dict(item.split('=', 1) for item in args.endpoint)
    subset = [m.strip() for m in args.modules_subset.split(',') if m.strip()]
    gene_set = load_gene_set(args.decipher_gene_set) if args.decipher_gene_set.is_file() else None
    info = pd.read_csv(args.module_info) if args.module_info.is_file() else None
    cohorts, frames = [], []
    for name in names:
        cohort = load_cohort(root / name, args.scores_dir, args.top_genes, gene_set, overrides.get(name), subset, info)
        print(f'{name}: {cohort["endpoint"]} n={len(cohort["event"])} events={int(cohort["event"].sum())} '
              f'modules={cohort["modules"].shape[1]} clinical={cohort["clinical_notes"] or "none"}', flush=True)
        if cohort['event'].sum() < MIN_EVENTS:
            print(f'  skipped: fewer than {MIN_EVENTS} events')
            continue
        cohorts.append(cohort)
        frames.append(evaluate_cohort(cohort, args.repeats, args.folds, args.seed, args.model, args.screen))
    results = pd.concat(frames, ignore_index=True)
    summary = summarize(results)
    loco = leave_one_cohort_out(cohorts) if len(cohorts) > 1 else pd.DataFrame()
    paired = leave_one_cohort_out_paired(cohorts) if len(cohorts) > 1 else pd.DataFrame()
    paired.to_csv(output / 'loco_with_clinical_baseline.csv', index=False, float_format='%.5g')
    if len(paired):
        print(paired.pivot(index='held_out', columns='feature_set', values='c_index').round(3).assign(
            mean_delta=paired[paired.feature_set == 'modules+clinical'].delta_vs_clinical.mean()).to_string())
    results.to_csv(output / 'cv_results.csv', index=False, float_format='%.5g')
    summary.to_csv(output / 'summary.csv', index=False, float_format='%.5g')
    loco.to_csv(output / 'loco.csv', index=False, float_format='%.5g')
    text = markdown(summary, loco)
    (output / 'summary.md').write_text(text)
    print(text)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
