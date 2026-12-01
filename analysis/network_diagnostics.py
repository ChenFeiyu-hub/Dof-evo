"""Rebuild the network and prior-gene supplement tables from a new Figure 3 analysis."""
from itertools import combinations
import json
from pathlib import Path

import numpy as np
import pandas as pd

PROJECTS = ('dof', 'psr1')
CONTRASTS = {'B_0': 'B', 'G_WINDOW_late': 'GL', 'I_WINDOW_late': 'IL'}
FOUR = ('CrPTC1', 'CrPTB7', 'CrPTB2', 'CrPHO1')
SIX = ('CrDOF', 'CrPSR1', *FOUR)
LAYERS = ('dof_experiment', 'shared', 'psr1_experiment')


def read(path):
    return pd.read_csv(path, sep='\t', low_memory=False)


def write(df, path):
    df.to_csv(path, index=False, sep='\t', na_rep='NA', float_format='%.12g')


def verify(ok, message):
    if not ok:
        raise ValueError(message)


def pair_keys(df):
    keys = [tuple(sorted(pair)) for pair in df[['source', 'target']].itertuples(index=False, name=None)]
    verify(len(keys) == len(set(keys)) and all(a != b for a, b in keys), 'Unexpected repeat or self edge')
    return keys


def networks(src, data):
    n = src / 'network'
    info = json.loads((src / 'network/NETWORK_COMPUTE.json').read_text(encoding='utf-8-sig'))
    display = json.loads((src / 'network/NETWORK_DISPLAY.json').read_text(encoding='utf-8-sig'))
    cfg = info['config']
    passed, shown = read(n / 'anchor_passed_edges.tsv.gz'), read(n / 'display_edges.tsv.gz')
    coverage = read(n / 'anchor_coverage.tsv')
    anchor_n = int(coverage.eligible_both.sum())
    gene_n = info['eligible_genes']
    verify(len(coverage) == info['fixed_anchor_count'] and anchor_n == info['eligible_anchor_count'], 'Anchor coverage differs from release')
    verify(anchor_n * (gene_n - anchor_n) + anchor_n * (anchor_n - 1) // 2 == info['tested_pairs'], 'Pair universe inconsistent')
    passed_keys, shown_keys = pair_keys(passed), set(pair_keys(shown))
    verify(shown_keys.issubset(set(passed_keys)), 'Displayed edges outside the full accepted set')
    inferred = {}
    for proj in PROJECTS:
        eligible = ((passed[f'{proj}_r'] >= cfg['edge_min_r']) &
                    (passed[f'{proj}_bootstrap_frequency'] >= cfg['bootstrap_min_frequency']) &
                    (passed[f'{proj}_loto_frequency'] >= cfg['loto_min_fraction']))
        verify(eligible.eq(passed[f'{proj}_selected']).all(), f'Edge criteria disagree for {proj}')
        inferred[proj] = eligible
    expected_layers = np.select([inferred['dof'] & inferred['psr1'], inferred['dof'], inferred['psr1']], ('shared', 'dof_experiment', 'psr1_experiment'), default='neither')
    verify((expected_layers == passed.layer).all(), 'Project flags disagree with reported edge layers')
    passed = passed.assign(displayed=[key in shown_keys for key in passed_keys])
    cols = ['source', 'target', 'layer', 'displayed', *[f'{p}_{k}' for p in PROJECTS for k in ('r','within_cell_r','bootstrap_frequency','loto_frequency')]]
    write(passed[cols], data / 'S14_passed_edges_and_display.tsv.gz')
    counts = []
    for name, edges, official in [('qualifying', passed, info['passed_layers']), ('displayed', shown, display['displayed_layers'])]:
        by_layer = edges.layer.value_counts().to_dict()
        verify(by_layer == official, 'Layer counts differ from release')
        counts.append(dict(stage=name, total=len(edges), **{k: by_layer[k] for k in LAYERS}))
    verify(len(passed) == info['passed_union'] and len(shown) == display['displayed_edges'], 'Edge totals disagree')
    write(pd.DataFrame(counts), data / 'S14_edge_counts.tsv')
    shared = passed.loc[passed.layer.eq('shared'), ['source','target', *[f'{p}_{k}' for p in PROJECTS for k in ('r','within_cell_r')]]]
    verify(np.isfinite(shared.iloc[:,2:].to_numpy()).all(), 'Incomplete paired correlations')
    write(shared, data / 'S14_shared_pairs.tsv.gz')
    distr = []
    for proj in PROJECTS:
        for metric in ('r','within_cell_r'):
            series = shared[f'{proj}_{metric}']
            distr.append(dict(project=proj, metric=metric, n=len(series), q25=series.quantile(.25), median=series.median(), q75=series.quantile(.75)))
    write(pd.DataFrame(distr), data / 'S14_shared_distribution.tsv')
    focal = read(n / 'six_focal_loci_all_pairs.tsv')
    expected = {frozenset(x) for x in combinations(SIX, 2)}
    verify(len(focal) == len(expected) and {frozenset(x) for x in focal[['source_label','target_label']].itertuples(index=False, name=None)} == expected, 'Focal genes incomplete')
    records = []
    for row in focal.to_dict('records'):
        entered = bool(row['entered_stability_screen'])
        verify(entered == (max(row['dof_r'], row['psr1_r']) >= cfg['candidate_min_r']), 'Candidate screen entry disagrees')
        key = tuple(sorted([row['source'],row['target']]))
        for proj in PROJECTS:
            flag = row[f'{proj}_selected']
            if entered:
                verify(pd.notna(flag) and isinstance(flag,(bool,np.bool_)), 'Missing or invalid stability result')
                state = 'passed' if flag else 'tested_not_passed'
            else:
                verify(pd.isna(flag), 'Unexpected result outside entry screen')
                state = 'not_screened'
            records.append(dict(source=row['source'],target=row['target'],source_label=row['source_label'],target_label=row['target_label'],project=proj,
                               r=row[f'{proj}_r'],within_cell_r=row[f'{proj}_within_cell_r'],screen_state=state,
                               bootstrap_frequency=row[f'{proj}_bootstrap_frequency'],loto_frequency=row[f'{proj}_loto_frequency'],pair_in_main_network=key in shown_keys))
    write(pd.DataFrame(records), data / 'S14_six_genes_all_pairs.tsv')
    threshold = read(n / 'threshold_sensitivity.tsv')
    primary = threshold[(threshold.r_cut == cfg['edge_min_r']) & (threshold.bootstrap_frequency_cut == cfg['bootstrap_min_frequency'])].iloc[0]
    verify(primary['both'] == len(shared) and primary['union'] == len(passed), 'Threshold table disagrees')
    return dict(screened_pairs=info['tested_pairs'],candidate_pairs=info['stability_candidates'],eligible_anchors=anchor_n,registered_anchors=len(coverage),
                eligible_genes=gene_n,samples=info['n_samples'],shared_pairs=len(shared),display_nodes=display['nodes'],thresholds=cfg)


def phosphate(src, data):
    reg = read(src / 'figures/figure3/inputs/prior_current_registry.tsv')
    main = read(src / 'figures/figure3/data/figure_rows.tsv')
    families = read(src / 'parameters/phosphate.tsv')
    effects = read(src / 'figures/figure3/inputs/prior_effects.tsv.gz')
    verify(reg.gene.is_unique and main.gene.is_unique and families.gene.is_unique, 'Gene registry duplication')
    verify(set(reg.gene) == set(families.gene) and set(main.gene) == set(reg.loc[reg.any_direct_DEG.eq(True),'gene']), 'Figure scope disagrees with registry')
    reg = reg.merge(families[['gene','family','family_order','sort_symbol']], on='gene', validate='one_to_one')
    main_order = dict(zip(main.gene, range(1, len(main)+1)))
    add = reg[~reg.gene.isin(main_order)].assign(self_locus=lambda d: d.symbol.eq('PSR1')).sort_values(['self_locus','family_order','sort_symbol','gene'])
    extra_order = {g:i for i,g in enumerate(add.gene, 1)}
    eff = effects[effects.contrast.isin(CONTRASTS)].set_index(['gene','contrast'])
    verify(eff.index.is_unique, 'Duplicate gene and contrast in effects table')
    records = []
    for gene in reg.itertuples(index=False):
        in_main = gene.gene in main_order
        for native,contrast in CONTRASTS.items():
            ix = (gene.gene,native)
            raw = eff.loc[ix] if ix in eff.index else None
            for proj in PROJECTS:
                testable = bool(raw[f'testable_{proj}']) if raw is not None else False
                detected = bool(raw[f'detected_{proj}']) if raw is not None else False
                effect = raw[f'log2FoldChange_{proj}'] if testable else np.nan
                q = raw[f'q_family_{proj}'] if testable else np.nan
                verify(not testable or (np.isfinite(q) and np.isfinite(effect)), 'Missing testable estimate')
                verify(detected == (testable and q < .05), 'Detection flag and original q/testability disagree')
                if detected:
                    verify(effect != 0, 'A detected effect has zero direction')
                state = 'positive' if detected and effect > 0 else 'negative' if detected else 'not_detected' if testable else 'unavailable'
                if raw is not None and testable:
                    verify(raw[f'state_{proj}'] == {'positive':'UP','negative':'DOWN','not_detected':'ND'}[state], 'Original and reconstructed direction disagree')
                why = 'testable' if testable else ('not_testable_for_contrast' if raw is not None else gene.reference_status)
                records.append(dict(gene=gene.gene,label=gene.label,family=gene.family,scope='figure3' if in_main else 'additional',
                                    row=main_order[gene.gene] if in_main else extra_order[gene.gene],module=gene.display_module,
                                    focal=gene.label in FOUR,self_locus=gene.symbol=='PSR1',contrast=contrast,project=proj,
                                    testable=testable,detected=detected,state=state,log2_effect=effect,q_family=q,availability=why))
    cells = pd.DataFrame(records).sort_values(['scope','row'],kind='stable')
    write(cells, data / 'S15_all45_gene_contrasts.tsv')
    summary = []
    for scope,block in [('figure3',cells[cells.scope.eq('figure3')]), ('all_prior',cells)]:
        for contrast in CONTRASTS.values():
            block_c = block[block.contrast.eq(contrast)]
            for proj in [*PROJECTS,'both']:
                if proj == 'both':
                    test = block_c.pivot(index='gene',columns='project',values='testable').all(axis=1)
                    hits = block_c.pivot(index='gene',columns='project',values='detected').all(axis=1)
                else:
                    by_gene = block_c[block_c.project.eq(proj)].set_index('gene')
                    test, hits = by_gene.testable, by_gene.detected
                hit_names = reg[reg.gene.isin(hits[hits].index)].label
                summary.append(dict(scope=scope,contrast=contrast,project=proj,registered_genes=block_c.gene.nunique(),n_testable=int(test.sum()),
                                    detected=int(hits.sum()),detected_perturbed_PSR1_locus=int(hit_names.eq('CrPSR1').any() and proj=='psr1'),detected_labels='|'.join(sorted(hit_names))))
    write(pd.DataFrame(summary), data / 'S15_scope_counts.tsv')
    return dict(registered=len(reg),figure3=len(main),additional=len(add),genes_with_records=len(set(eff.index.get_level_values(0)) & set(reg.gene)),cells=len(cells),contrast_family_q=.05)


