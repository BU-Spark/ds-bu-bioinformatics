"""Present the verified GSVA outcome release for the team."""
import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter, NullLocator
from matplotlib.colors import TwoSlopeNorm
import numpy as np
import pandas as pd


NAMES = {
    'belfast-v1': 'Belfast', 'cambridge-v2': 'Cambridge', 'cancermap-v1': 'CancerMap',
    'cit-fullsource-v1': 'CIT', 'cpc-gene-v1': 'CPC-GENE', 'cpgea-public-v1': 'CPGEA',
    'den-v1': 'Den', 'dkfz-eopc-public-recovery-v1': 'DKFZ', 'erho-v1': 'Erho',
    'karnes-v1': 'Karnes', 'klein-v1': 'Klein', 'long-v1': 'Long',
    'mortensen-v1': 'Mortensen', 'moscow-v1': 'Moscow', 'nakagawa-v1': 'Nakagawa',
    'sboner-v2': 'Sboner', 'stockholm-v1': 'Stockholm', 'sun-v1': 'Sun',
    'taylor-v2': 'Taylor', 'tcga-prad-v2': 'TCGA',
}
BLUE, RED, TEAL, GREY = '#2563a6', '#bc4b3b', '#087f82', '#64748b'


def style():
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10,
                         'axes.spines.top': False, 'axes.spines.right': False,
                         'axes.titleweight': 'bold', 'axes.labelcolor': '#334155',
                         'text.color': '#172b43', 'axes.edgecolor': '#cbd5e1',
                         'svg.hashsalt': 'camplab-gsva-results',
                         'savefig.facecolor': 'white'})


def save(fig, figures, name):
    fig.savefig(figures / f'{name}.png', dpi=170, bbox_inches='tight')
    svg = figures / f'{name}.svg'
    fig.savefig(svg, bbox_inches='tight', metadata={'Date': None})
    svg.write_text('\n'.join(line.rstrip() for line in svg.read_text().splitlines()) + '\n')
    plt.close(fig)


def endpoint_chart(summary, figures):
    fig = plt.figure(figsize=(16, 13))
    grid = fig.add_gridspec(1, 2, width_ratios=[4.4, 1.1], wspace=.14)
    ax = fig.add_subplot(grid[0, 0])
    counts = fig.add_subplot(grid[0, 1], sharey=ax)
    y = np.arange(len(summary))
    # Shortlisted survival associations are a subset of all evidence associations.
    ax.barh(y, summary.survival_count, color=TEAL, label='Survival shortlist (subset of evidence hits)')
    ax.barh(y, summary.evidence_count - summary.survival_count,
            left=summary.survival_count, color='#97b8d6', label='Other evidence hits')
    labels = [f'{NAMES[r.snapshot]}  ·  {r.endpoint.upper().replace("_", " ")}'
              for r in summary.itertuples()]
    ax.set_yticks(y, labels)
    for i, row in enumerate(summary.itertuples()):
        if row.tested:
            hit_word = 'hit' if row.evidence_count == 1 else 'hits'
            suffix = f'{row.evidence_count} {hit_word} / {row.tested} modules'
            ax.text(max(row.evidence_count, 0) + .3, i, suffix, va='center', fontsize=9, color=GREY)
            counts.text(.22, i, f'{row.analysis_events + row.analysis_other:,}', ha='center', va='center', fontsize=10)
            counts.text(.78, i, f'{row.analysis_events:,}', ha='center', va='center', fontsize=10)
        else:
            reason = 'No scored modules' if row.scored_modules == 0 else row.decision
            if row.scored_modules == 0 and row.known_status == 0:
                reason += '; no outcome labels'
            ax.text(.3, i, 'Not tested · ' + reason.lower(), va='center', fontsize=9, color=GREY)
            counts.text(.22, i, '—', ha='center', va='center', color=GREY)
            counts.text(.78, i, '—', ha='center', va='center', color=GREY)
    ax.invert_yaxis()
    ax.set_xlim(0, max(summary.evidence_count.max() + 9, 15))
    ax.set_xlabel('Number of module–outcome associations passing effect and both FDR filters')
    ax.xaxis.set_major_locator(plt.MaxNLocator(integer=True))
    ax.set_axisbelow(True)
    ax.grid(axis='x', alpha=.18)
    counts.set_axis_off()
    counts.text(.22, 1.025, 'Profiles\nanalyzed', transform=counts.transAxes, ha='center', weight='bold', fontsize=10)
    counts.text(.78, 1.025, 'Events /\ncases', transform=counts.transAxes, ha='center', weight='bold', fontsize=10)
    fig.text(.26, .98, 'Outcome associations: modules and patient profiles', fontsize=18, weight='bold')
    fig.text(.26, .95, f'All {len(summary)} study–endpoint combinations · bars count MODULES, not patients.', fontsize=11)
    fig.text(.26, .927, 'Patient profiles and event/case counts are listed separately on the right.', fontsize=10)
    ax.legend(loc='lower left', bbox_to_anchor=(.26, .89), bbox_transform=fig.transFigure,
              frameon=False, ncol=2, fontsize=9)
    fig.text(.02, .015, 'Profiles analyzed = records used for that endpoint; do not sum rows because endpoints share patients.\n'
             'Events/cases = observed events in survival analyses or recorded cases in status analyses. Dash = no test performed.\n'
             'Evidence: effect floor + both BH q ≤ 0.05 filters. Exploratory, unadjusted analyses.', fontsize=9, color=GREY)
    fig.subplots_adjust(left=.26, right=.98, bottom=.10, top=.83)
    save(fig, figures, 'endpoint_overview_clinical_v2')
    for suffix in ['png', 'svg']:
        (figures / f'endpoint_overview.{suffix}').unlink(missing_ok=True)


def forest(candidates, figures):
    groups = [('tcga-prad-v2', 'pfi'), ('tcga-prad-v2', 'dfi'),
              ('stockholm-v1', 'bcr'), ('taylor-v2', 'dfs')]
    groups += [key for key in candidates.groupby(['snapshot', 'endpoint']).groups if key not in groups]
    ordered, positions, headings, cursor = [], [], [], 0
    for snapshot, endpoint in groups:
        group = candidates.loc[(candidates.snapshot == snapshot) & (candidates.endpoint == endpoint)]
        if group.empty:
            continue
        first = group.iloc[0]
        headings.append((cursor, f'{NAMES[snapshot]} · {endpoint.upper()}    n={first.n}, events={first.events}'))
        cursor += 1.2
        for row in group.sort_values('hr').itertuples():
            ordered.append(row)
            positions.append(cursor)
            cursor += 1
        cursor += .8
    fig, ax = plt.subplots(figsize=(13.5, 14.5))
    for row, y in zip(ordered, positions):
        color = RED if row.hr > 1 else BLUE
        ax.errorbar(row.hr, y, xerr=[[row.hr-row.ci_low], [row.ci_high-row.hr]],
                    fmt='o', color=color, capsize=3, markersize=5, linewidth=1.5)
        ax.text(1.025, y, f'{row.hr:.2f}  ({row.ci_low:.2f}–{row.ci_high:.2f})',
                transform=ax.get_yaxis_transform(), va='center', fontsize=9)
    for y, label in headings:
        ax.text(-.69, y, label, transform=ax.get_yaxis_transform(), va='center', fontsize=11, weight='bold')
        ax.axhspan(y-.4, y+.4, color='#eef3f8', zorder=-1)
    ax.set_yticks(positions, [f'{r.module} · {r.annotation}' + ('*' if r.module == 'L60' else '') for r in ordered])
    ax.set_ylim(cursor-.3, -1)
    ax.set_xscale('log')
    ax.set_xlim(.25, 5)
    ax.set_xticks([.25, .5, 1, 2, 4], ['0.25', '0.5', '1', '2', '4'])
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.axvline(1, color=GREY, linestyle='--', linewidth=1)
    ax.grid(axis='x', alpha=.18)
    ax.set_xlabel('Hazard ratio per 1 SD higher score (log scale)\nLower event hazard  ←  1 = no association  →  Higher event hazard', labelpad=12)
    fig.text(.03, .98, 'Survival shortlist: effect sizes and uncertainty', fontsize=18, weight='bold')
    fig.text(.03, .955, f'All {len(candidates)} shortlisted associations · univariable Cox estimates · bars show nominal 95% confidence intervals', fontsize=10)
    ax.text(1.025, 1.005, 'HR (95% CI)', transform=ax.transAxes, weight='bold', fontsize=10)
    fig.text(.02, .018, '* L60 retains an unresolved workbook annotation; its name does not establish a biological mechanism.\n'
             'These selected estimates are measured in the discovery data. No adjustment for clinical factors or external validation is shown.\n'
             'Confidence intervals are not simultaneous or selection-adjusted. Separate endpoints must not be treated as equivalent.',
             fontsize=9, color=GREY)
    fig.subplots_adjust(left=.43, right=.81, top=.91, bottom=.10)
    save(fig, figures, 'survival_forest')


def consistency(results, candidates, figures):
    columns = [('cambridge-v2', 'bcr'), ('cit-fullsource-v1', 'bcr'), ('cpc-gene-v1', 'bcr'),
               ('dkfz-eopc-public-recovery-v1', 'bcr'), ('long-v1', 'bcr'),
               ('mortensen-v1', 'bcr'), ('stockholm-v1', 'bcr'), ('taylor-v2', 'dfs'), ('tcga-prad-v2', 'pfi')]
    modules = sorted(candidates.module.unique(), key=lambda x: int(x[1:]))
    annotations = candidates.drop_duplicates('module').set_index('module').annotation
    values = np.full((len(modules), len(columns)), np.nan)
    marks = []
    for j, (snapshot, endpoint) in enumerate(columns):
        group = results.loc[(results.snapshot == snapshot) & (results.endpoint == endpoint)].set_index('module')
        for i, module in enumerate(modules):
            if module in group.index:
                row = group.loc[module]
                values[i, j] = row.effect
                if row.effect_and_fdr:
                    marks.append((i, j))
    fig, ax = plt.subplots(figsize=(14.5, 12))
    cmap = plt.get_cmap('RdBu_r').copy()
    cmap.set_bad('#e2e8f0')
    art = ax.imshow(np.ma.masked_invalid(values), cmap=cmap, norm=TwoSlopeNorm(vmin=-.6, vcenter=0, vmax=.6), aspect='auto')
    ax.set_xticks(range(len(columns)), [f'{NAMES[s]}\n{e.upper()}' for s, e in columns], fontsize=10)
    ax.set_yticks(range(len(modules)), [f'{m} · {annotations[m]}' + ('*' if m == 'L60' else '') for m in modules])
    ax.tick_params(length=0, pad=10)
    marked = set(marks)
    for i in range(len(modules)):
        for j in range(len(columns)):
            if np.isfinite(values[i, j]):
                label = f'{values[i,j]:+.2f}' + (' •' if (i, j) in marked else '')
                ax.text(j, i, label, ha='center', va='center', fontsize=9,
                        color='white' if abs(values[i,j]) > .36 else '#172b43')
            else:
                ax.text(j, i, 'NA', ha='center', va='center', fontsize=9, color=GREY)
    ax.set_title('Do selected modules point in the same direction?', loc='left', fontsize=17, pad=40)
    ax.text(0, 1.025, f'{len(modules)} distinct shortlisted modules · one recurrence/progression endpoint per survival cohort',
            transform=ax.transAxes, fontsize=10)
    cb = fig.colorbar(art, ax=ax, fraction=.035, pad=.025)
    cb.set_label('Signed concordance (2C − 1)\nBlue: later events at higher scores · Red: earlier events', fontsize=9)
    fig.text(.02, .018, '• Passes effect + both FDR filters; unmarked cells did not pass. NA = module not scored.\n'
             'Endpoints differ between studies. This is a descriptive comparison after full-data selection, not independent validation.\n'
             '* L60 annotation unresolved. DFI and mortality endpoints are omitted from this view; see the complete endpoint overview.',
             fontsize=9, color=GREY)
    fig.subplots_adjust(left=.39, right=.94, top=.88, bottom=.12)
    save(fig, figures, 'cross_cohort_direction')


def make_readme(results, summary, candidates, profile_counts):
    evidence = results.loc[results.effect_and_fdr]
    tested = summary.loc[summary.tested.gt(0)]
    body = [
        '# GSVA results: modules associated with each study’s outcomes', '',
        '**For the November 30 team meeting · Mansur Orazkhan · exploratory discovery analysis**', '',
        'We tested module activity against each study’s annotated clinical outcomes, rather than only comparing modules with one another. '
        f'**{len(evidence)} module–outcome associations passed our effect-size and false-discovery filters.** '
        f'**{len(candidates)} associations ({candidates.module.nunique()} distinct modules) also passed the stricter survival shortlist.** '
        'These are candidates for follow-up, not validated predictors.', '',
        '| What was checked? | Result |', '|---|---:|',
        f'| Studies audited | {summary.snapshot.nunique()} |',
        '| Profiles with computed GSVA scores | 3,295 across 18 cohorts |',
        f'| Profiles actually used in outcome tests | {int(profile_counts.profiles_analyzed.sum()):,} across {len(profile_counts)} cohorts |',
        f'| Annotated study–endpoint combinations | {len(summary)} |',
        f'| Combinations actually tested | {len(tested)} across {tested.snapshot.nunique()} studies |',
        f'| Module–outcome tests | {len(results):,} |',
        f'| Passed effect-size threshold | {int(results.passes_effect_threshold.sum())} |',
        f'| Passed effect-size + both FDR filters | {len(evidence)} |',
        f'| Survival shortlist | {len(candidates)} associations / {candidates.module.nunique()} modules |', '',
        '**Clinical data update:** exact-linked author data recovered BCR and metastatic-relapse follow-up for '
        '**208/213 CPC-GENE patients** and confirmed BCR follow-up in months for **82/95 DKFZ patients**. '
        'The [20-study clinical audit](../clinical_audit/README.md) identifies the four studies still lacking linked outcome labels '
        'and explains which other studies have labels but limited survival analysis. '
        'CPC-GENE is now tested, with no associations passing both effect/FDR filters. '
        'DKFZ L60 passes the evidence filters but has a proportional-hazards flag and is excluded from the survival shortlist.', '',
        '## 1. Where are the results?', '',
        '![Every endpoint: module hits on the left, analyzed profiles and events on the right](figures/endpoint_overview_clinical_v2.png)', '',
        '**Read this chart:** each bar counts module–outcome associations passing the effect and both FDR filters. '
        'Teal is the stricter survival subset; the lighter segment contains the other evidence hits. '
        'A tested endpoint with zero hits differs from an endpoint that could not be tested. '
        '**“15 hits / 134 modules” counts modules, not patients.** The columns on the right show the actual analyzed profiles and events/cases. '
        'For example, TCGA PFI uses **484 profiles and 91 events**. '
        'The overall profile count counts each sample once within its cohort across endpoints; it is not a count of verified unique patients across studies. '
        'See [the analyzed-profile counts by cohort](analysis_profiles_by_cohort.csv).', '',
        f'{evidence.snapshot.nunique()} studies have qualifying associations. **{int(candidates.snapshot.eq("tcga-prad-v2").sum())} of the {len(candidates)} survival associations come from TCGA**, across PFI and DFI; '
        'those endpoints share patients. No tested metastasis or mortality endpoint passed the combined filters. '
        'Sparse events, missing labels and restricted designs limit what those negative screens mean.', '',
        '**Why are some endpoints not tested?** CancerMap’s clinical workbook is identified but could not be retrieved '
        'because the publisher/PMC download routes returned access errors. Den and Karnes lack a verified individual-outcome '
        'table linked to our sample IDs in the sources checked. Klein lacks linked outcome labels and eligible module scores. '
        'Nakagawa has outcome labels but no eligible module scores on its targeted panel. '
        'These are specific data/linkage or gene-coverage limitations, not evidence that the studies never collected outcomes.', '',
        '## 2. Which modules should the team inspect?', '',
        f'This table contains **all {len(evidence)} evidence associations**. Arrows indicate the direction of association: '
        '↑ higher scores in recorded cases or earlier events; ↓ lower scores in cases or later events. '
        'Directions describe associations and do not establish causal effects.', '',
        '| Study | Endpoint | Method | Events / other | Evidence modules | Survival shortlist |',
        '|---|---|---|---:|---|---:|',
    ]
    for row in summary.loc[summary.evidence_count.gt(0)].itertuples():
        group = evidence.loc[(evidence.snapshot == row.snapshot) & (evidence.endpoint == row.endpoint)]
        module_list = ', '.join(f'{r.module} {"↑" if r.effect > 0 else "↓"}' for r in group.itertuples())
        body.append(f'| {NAMES[row.snapshot]} | {row.endpoint.upper().replace("_", " ")} | '
                    f'{"Survival" if group.iloc[0].method == "time_to_event" else "Recorded status"} | '
                    f'{row.analysis_events} / {row.analysis_other} | {module_list} | {row.survival_count} |')
    body += [
        '', 'For module names, effects, hazard ratios, confidence intervals and q-values, open '
        f'[the {len(evidence)}-row evidence table](evidence_hits.csv). The [endpoint summary](endpoint_summary.csv) '
        f'includes all {len(summary)} combinations, including the endpoints with zero hits or no available analysis.', '',
        '## 3. How large are the survival associations?', '',
        '![All survival-shortlist hazard ratios, with 95 percent confidence intervals, grouped by cohort and endpoint](figures/survival_forest.png)', '',
        '**Read this plot:** each dot is a hazard ratio per one standard deviation higher module score. '
        'Bars show nominal 95% confidence intervals; 1 means no association. Blue is lower event hazard and red is higher event hazard. '
        'The estimates are unadjusted for clinical factors, selected in the discovery data, and the intervals are not corrected for selection.', '',
        'Examples: TCGA DNA replication (L11) has PFI HR **1.78 (1.45–2.19)**; '
        'Stockholm androgen-independent proliferation (L149) has BCR HR **1.87 (1.36–2.57)**; '
        'Taylor nuclear transportation (L23) has DFS HR **2.21 (1.44–3.41)**. '
        'L60’s workbook label “Neuroendocrine” remains unresolved; do not interpret its inverse association as a protective biological mechanism.', '',
        '## 4. Do the directions agree across cohorts?', '',
        '![Signed concordance of shortlisted modules across survival cohorts, with evidence hits marked](figures/cross_cohort_direction.png)', '',
        '**Read this heatmap:** blue means higher scores rank later events; red means earlier events. '
        'A dot marks an effect-plus-FDR hit. Unmarked cells are still shown so the figure does not hide weak or inconsistent results. '
        'Gray NA means the module was not scored. This view uses one recurrence/progression endpoint per survival cohort; '
        'the overview and CSVs retain all other endpoints.', '',
        '**Encouraging:** L59 (AR), L83 (EMT) and L110 (PI3K) qualify for the survival shortlist in both Stockholm and TCGA with matching directions. '
        '**Limit:** endpoints differ, studies may overlap, and all cohorts participated in discovery. This is not a held-out replication test.', '',
        '## 5. What counts as a hit?', '',
        '| Analysis | Effect floor | Additional evidence requirement |', '|---|---|---|',
        '| Time-to-event | Absolute signed concordance ≥ 0.20 (direction-oriented C ≥ 0.60) | Cox p-values: BH q ≤ 0.05 within endpoint and across survival tests |',
        '| Recorded case/noncase status | Absolute rank-biserial correlation ≥ 0.30 (direction-oriented ordering probability ≥ 0.65) | Mann–Whitney p-values: BH q ≤ 0.05 within endpoint and across status tests |',
        '| Survival shortlist | Pass survival evidence filters | ≥10 events, ≥10 censored records, completed PH test with p ≥ 0.05 |', '',
        'The two FDR screens are not independent confirmations. A nonsignificant proportional-hazards test does not prove the assumption. '
        'Status-only analyses cannot account for differing follow-up and do not estimate time-specific future risk.', '',
        '**Why not use 0.8?** The meeting suggested a strong-correlation cutoff. These endpoint-specific effects are not Pearson correlations. '
        'Applying |effect| ≥ 0.8 yields only TCGA DSS L18 and L119, both based on five deaths; neither passes FDR or the survival shortlist. '
        'See [the strict-cutoff audit](effect_ge_0_8.csv). The moderate thresholds are documented exploratory choices, not established clinical cutoffs.', '',
        '## 6. What can William and Patrick use?', '',
        '- **Patrick:** use the [survival shortlist](survival_candidates.csv) and full confidence intervals for endpoint-specific review. '
        'Check clinical adjustment and endpoint definitions before making prognostic claims.',
        '- **William:** use these results to define discovery hypotheses. Repeat feature selection inside training folds, '
        'compare clinical-only versus clinical-plus-module models, and validate on unseen patients. '
        'Saved cohort-wide GSVA scores also need a fold-aware or frozen reference for inductive prediction.',
        '- **Team:** confirm the eight priority cohorts and check overlapping patients before designating a primary validation set. '
        'The current analysis covers all available endpoints without pooling cohorts.', '',
        '**Evidence status:** useful exploratory associations; independent prognostic value, improved prediction and clinical usefulness are not established.', '',
        '## Definitions', '',
        '| Label | Meaning |', '|---|---|',
        '| BCR | Biochemical recurrence |', '| DFS | Disease-free survival |',
        '| PFI / DFI | Progression-free interval / disease-free interval |',
        '| OS / DSS | Overall survival / disease-specific survival |',
        '| PCSM | Prostate-cancer-specific mortality |',
        '| HR / CI | Hazard ratio / confidence interval |',
        '| FDR / BH | False discovery rate / Benjamini–Hochberg correction |', '',
        'These labels do not replace study-specific definitions, time origins or coding. '
        'Check [the endpoint audit](endpoint_audit.csv) and each cohort’s metadata.', '',
        '## Files and reproduction', '',
        '- **[Download the computed GSVA score matrices](../gsva_scores/README.md)** — ready-to-use CSVs for all cohort exports; no GSVA rerun needed.',
        f'- [All {len(results):,} association tests](all_associations.csv), including unsuccessful screens.',
        f'- [{int(results.passes_effect_threshold.sum())} effect-threshold hits](threshold_hits.csv), before requiring both FDR screens.',
        f'- [{len(evidence)} evidence associations](evidence_hits.csv) and [{len(candidates)} survival associations](survival_candidates.csv).',
        '- [Verification](verification.json), [screen settings and source hashes](manifest.json), '
        '[scoring validation](scoring_validation.json) and [screen checksums](checksums.sha256).',
        '- [Methods, team handoff and presentation notes](../../gsva_outcome_handoff.md).', '',
        'Regenerate the figures and this page from the committed aggregate CSVs:', '',
        '```sh',
        'MPLCONFIGDIR=/tmp/dsbio-matplotlib .venv/bin/python scripts/gsva/present_results.py',
        '```', '',
        'The figure script requires pandas, NumPy and Matplotlib, already used by this project. '
        'Figures use aggregate results only. The separate score download supplies sample-level GSVA matrices; '
        'raw expression and clinical outcome records are not included. '
        'PNG files render on GitHub; SVG copies support poster or slide reuse. '
        'Presentation outputs have their own [checksum manifest](presentation_manifest.json), separate from the analysis checksums.', '',
    ]
    return '\n'.join(body)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results', type=Path, default=Path('docs/results/gsva_outcomes'))
    args = parser.parse_args()
    out = args.results
    for line in (out / 'checksums.sha256').read_text().splitlines():
        expected, name = line.split(maxsplit=1)
        if hashlib.sha256((out / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f'Analysis checksum mismatch: {name}')
    results = pd.read_csv(out / 'all_associations.csv')
    summary = pd.read_csv(out / 'endpoint_summary.csv')
    candidates = pd.read_csv(out / 'survival_candidates.csv')
    profile_counts = pd.read_csv(out / 'analysis_profiles_by_cohort.csv')
    figures = out / 'figures'
    figures.mkdir(exist_ok=True)
    style()
    endpoint_chart(summary, figures)
    forest(candidates, figures)
    consistency(results, candidates, figures)
    (out / 'README.md').write_text(make_readme(results, summary, candidates, profile_counts))
    paths = [Path(__file__), out / 'all_associations.csv', out / 'endpoint_summary.csv',
             out / 'survival_candidates.csv', out / 'analysis_profiles_by_cohort.csv', out / 'README.md', *sorted(figures.glob('*'))]
    provenance = {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    (out / 'presentation_manifest.json').write_text(json.dumps(provenance, indent=2) + '\n')
    print(f'Created team results page and three PNG/SVG figure pairs in {out}')


if __name__ == '__main__':
    main()
