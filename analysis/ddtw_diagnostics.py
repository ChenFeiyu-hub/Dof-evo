"""Reconstruct DDTW diagnostics from frozen centers; do not refit or relabel data.

The numerical rules follow analysis/lib/trajectory_math.R. SciPy natural
cubic splines are checked against all 33 archived R score triples before
anything is exported. Equality includes the archived hierarchical labels.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline

import sys
ROOT = Path(sys.argv[1]).resolve(strict=True)
OUT = ROOT / 'ddtw_diagnostics'
OUT.mkdir(exist_ok=True)
HOURS = np.array([0, 3, 6, 12, 24], dtype=float)
EXAMPLES = ['WT_M09_S06', 'WT_M09_S07', 'WT_M09_S02', 'WT_M09_S05']
THRESHOLDS = {'shape': .15, 'span': .15, 'phase': .25}


def classify(shape, span, phase):
    if shape > .15:
        return 'Shape_Diverged'
    if span > .15:
        return 'Amp_Altered'
    if phase > .25:
        return 'Phase_Shifted'
    return 'Conserved'


def reconstruct(wt, mutant):
    n = 100
    t = np.linspace(0, 24, n)
    dt = t[1] - t[0]
    a = CubicSpline(HOURS, wt, bc_type='natural')(t)
    b = CubicSpline(HOURS, mutant, bc_type='natural')(t)
    # Central differences, with first-order endpoint differences, match R.
    da = np.gradient(a, dt, edge_order=1)
    db = np.gradient(b, dt, edge_order=1)
    local = (da[:, None] - db[None, :]) ** 2
    cumulative = np.full((n + 1, n + 1), np.inf)
    cumulative[0, 0] = 0
    for i in range(1, n + 1):
        for j in range(1, n + 1):
            cumulative[i, j] = local[i-1, j-1] + min(
                cumulative[i-1, j], cumulative[i, j-1], cumulative[i-1, j-1])
    i, j = n, n
    path = [(i, j)]
    while i > 1 or j > 1:
        if i == 1:
            j -= 1
        elif j == 1:
            i -= 1
        else:
            # Preserve the R tie priority: up, left, diagonal.
            move = int(np.argmin([cumulative[i-1, j], cumulative[i, j-1],
                                 cumulative[i-1, j-1]]))
            if move == 0:
                i -= 1
            elif move == 1:
                j -= 1
            else:
                i -= 1
                j -= 1
        path.append((i, j))
    path = np.array(path[::-1], dtype=int)
    length = len(path)
    normalized_distance = np.sqrt(cumulative[-1, -1]) / np.sqrt(length)
    derivative_range = max(np.ptp(da), np.ptp(db), 1e-6)
    shape = min(normalized_distance / (derivative_range + 1e-6), 1.)
    span = abs(np.ptp(wt) - np.ptp(mutant)) / (np.ptp(wt) + np.ptp(mutant) + 1e-10)
    phase = min(np.abs(path[:, 1] - path[:, 0]).mean() / (n / 2), 1.)
    assert tuple(path[0]) == (1, 1) and tuple(path[-1]) == (n, n)
    assert np.all(np.isin(np.diff(path, axis=0), [0, 1]))
    np.testing.assert_allclose(local[path[:, 0]-1, path[:, 1]-1].sum(),
                               cumulative[-1, -1], atol=1e-12)
    return {'t': t, 'wt': a, 'mutant': b, 'derivative_wt': da,
            'derivative_mutant': db, 'path': path, 'local_cost': local,
            'shape': shape, 'span': span, 'phase': phase,
            'path_length': length, 'fate': classify(shape, span, phase)}


def main():
    curves = pd.read_csv(ROOT/'fate/centroid_trajectories.tsv', sep='\t')
    source = pd.read_csv(ROOT/'fate/subcluster_summary.tsv', sep='\t').rename(columns={'n_highest_membership':'n'})
    selection = pd.read_csv(ROOT/'fate/c_selection.tsv', sep='\t')
    assert len(source) == 33 and source.n.sum() == 2234
    chosen = selection[selection.selected].set_index('module')
    assert chosen.c.tolist() == [2, 2, 4, 2, 2, 3, 7, 3, 8]
    assert chosen.selection_method.eq('global_kwon_minimum').all()
    for module, rows in selection.groupby('module'):
        assert rows.c.tolist() == list(range(2, 9))
        assert int(rows.loc[rows.kwon.idxmin(), 'c']) == int(chosen.loc[module, 'c'])
        assert source[source.module.eq(module)].c.eq(chosen.loc[module, 'c']).all()
    audits, grid, paths, costs = [], [], [], []
    for row in source.itertuples():
        p = curves[curves.subcluster.eq(row.subcluster)].sort_values('hour')
        np.testing.assert_array_equal(p.hour, HOURS)
        result = reconstruct(p.WT_parent.to_numpy(), p.dof_center.to_numpy())
        rec = {'module': row.module, 'subcluster': row.subcluster,
               'n': row.n, 'fate_original': row.fate, 'fate_reconstructed': result['fate'],
               'path_length': result['path_length'], 'example': row.subcluster in EXAMPLES}
        for key in THRESHOLDS:
            rec[key+'_original'] = getattr(row, key)
            rec[key+'_reconstructed'] = result[key]
            rec[key+'_absolute_error'] = abs(result[key]-getattr(row, key))
            np.testing.assert_allclose(result[key], getattr(row, key), atol=1e-10, rtol=0)
        assert result['fate'] == row.fate
        audits.append(rec)
        g = pd.DataFrame({k: result[k] for k in
                          ['t', 'wt', 'mutant', 'derivative_wt', 'derivative_mutant']})
        g.insert(0, 'subcluster', row.subcluster)
        g.insert(1, 'grid_index', np.arange(1, 101))
        grid.append(g)
        pth = result['path']
        paths.append(pd.DataFrame({'subcluster': row.subcluster,
            'step': np.arange(1, len(pth)+1), 'i_WT': pth[:, 0], 'j_Crdof': pth[:, 1],
            'time_WT': result['t'][pth[:, 0]-1], 'time_Crdof': result['t'][pth[:, 1]-1],
            'local_cost': result['local_cost'][pth[:, 0]-1, pth[:, 1]-1]}))
        if row.subcluster in EXAMPLES:
            ii, jj = np.indices((100, 100))
            costs.append(pd.DataFrame({'subcluster': row.subcluster,
                'i_WT': ii.ravel()+1, 'j_Crdof': jj.ravel()+1,
                'local_cost': result['local_cost'].ravel()}))
    audit = pd.DataFrame(audits)
    audit.to_csv(OUT/'ddtw_reconstruction_audit.tsv', sep='\t', index=False)
    for name, frames in [('ddtw_grid.tsv.gz', grid), ('ddtw_paths.tsv.gz', paths),
                         ('ddtw_example_local_costs.tsv.gz', costs)]:
        pd.concat(frames, ignore_index=True).to_csv(OUT/name, sep='\t', index=False)
    summary = {'status': 'PASS', 'n_subclusters': 33, 'n_genes': 2234,
        'all_archived_labels_reproduced': True,
        'max_absolute_score_error': float(audit.filter(like='_absolute_error').to_numpy().max()),
        'thresholds': THRESHOLDS, 'grid_points': 100, 'observed_time_points': HOURS.tolist(),
        'interpolation': 'natural cubic spline', 'derivative': 'central finite difference',
        'warping_window': None, 'backtrack_tie_order': ['up', 'left', 'diagonal'],
        'examples_in_display_order': EXAMPLES,
        'example_selection': 'Four illustrative subgroups of the same M09 WT parent: conserved, phase-shifted, primarily shape-diverged, and joint shape/phase exceedance. Illustrative selections after inspecting the scores, not a validation sample.',
        'max_span_score': float(source.span.max()), 'n_span_above_threshold': int(source.span.gt(.15).sum()),
        'no_clustering_refit': True, 'no_new_labels': True,
        'local_selection_source': 'fate/c_selection.tsv',
        'local_selection_rule': 'Kwon minimum over k=2..8; no local gene-split validation computed'}
    (OUT/'ddtw_reconstruction.json').write_text(
        json.dumps(summary, indent=2)+'\n', encoding='utf-8')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
