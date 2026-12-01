from plotenv import plot_data, plot_output, plot_font
"""S3 parameter/decision diagnostics and S4 real DDTW worked examples."""
import json
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib import patheffects
from matplotlib.colors import Normalize
from matplotlib.ticker import MaxNLocator
import draw_figures as g


def s3():
    g.setup()
    f = g.page()
    scan = g.read('fate_local_k_selection.tsv')
    sub = g.read('fate_subclusters_mu04.tsv')
    sizes = sub.groupby('module').n.sum()
    g.letter(f, 16, 17, 'A')
    g.text(f, 29, 17, 'Local subcluster selection', fontsize=8)
    # These are the actual single-seed selection curves, not resampling means.
    for i, module in enumerate(g.MODS):
        col, row = i % 3, i // 3
        x, y = 29 + col*58, 39 + row*49
        ax = g.axmm(f, x, y, 46, 30)
        data = scan[scan.module.eq(module)].sort_values('c')
        pick = data[data.selected].iloc[0]
        ax.plot(data.c, data.kwon, color='#788B96', marker='o', ms=2.1, lw=.7)
        ax.axvline(pick.c, color='#AFBDC6', lw=.55, ls=(0, (2, 2)), zorder=0)
        marker = 's' if pick.at_boundary else 'o'
        ax.scatter([pick.c], [pick.kwon], marker=marker, s=27, c=g.WT,
                   edgecolors='white', linewidths=.5, zorder=4)
        ax.set_xlim(1.65, 8.35)
        ax.set_xticks(range(2, 9))
        low, high = data.kwon.min(), data.kwon.max()
        pad = max((high-low)*.15, high*.07)
        ax.set_ylim(max(0, low-pad), high+pad)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=3, integer=True))
        ax.yaxis.grid(True, color='#E7ECEF', lw=.4)
        ax.set_axisbelow(True)
        if col == 0:
            ax.set_ylabel('Kwon index', labelpad=3, fontsize=7)
        if row == 2:
            ax.set_xlabel('Local subclusters (k)', labelpad=2, fontsize=7)
        g.text(f, x, y-8, module[3:], fontsize=7.5, fontweight='bold')
        g.text(f, x+13, y-8, f'n={sizes[module]}   k={int(pick.c)}', fontsize=6.8)
        ax.tick_params(labelsize=6.5, pad=2)
    handles = [Line2D([], [], color=g.WT, marker='o', ls='none', ms=3.4,
                      label='Selected k (interior)'),
               Line2D([], [], color=g.WT, marker='s', ls='none', ms=3.4,
                      label='Selected k (scan boundary)')]
    f.legend(handles=handles, loc='upper right', bbox_to_anchor=(193/g.W, 1-16/g.H),
             frameon=False, ncol=2, fontsize=6.3, handletextpad=.4, columnspacing=1)
    # All 33 centers, not one gene per point. Span never exceeds the threshold.
    g.letter(f, 16, 186, 'B')
    g.text(f, 29, 186, 'DDTW distances and classification', fontsize=7.4)
    ax = g.axmm(f, 30, 201, 77, 63)
    assert len(sub) == 33 and sub.span.max() < .15
    ax.axvspan(.15, .365, color=g.FATE['Shape_Diverged'], alpha=.045, zorder=-2)
    ax.axvline(.15, color='#737D83', lw=.65, ls=(0, (3, 2)))
    ax.axhline(.25, color='#737D83', lw=.65, ls=(0, (3, 2)))
    for row in sub.sort_values('n', ascending=False).itertuples():
        ax.scatter(row.shape, row.phase, s=.45*row.n, color=g.FATE[row.fate],
                   alpha=.9, linewidths=.35, edgecolor='white', zorder=3)
    label_positions = {
        'WT_M04_S02': (.004, .312),
        'WT_M02_S02': (.025, .367),
        'WT_M03_S04': (.105, .290),
        'WT_M09_S07': (.004, .450),
        'WT_M09_S01': (.110, .535),
        'WT_M08_S03': (.213, .169),
        'WT_M07_S05': (.272, .230),
        'WT_M07_S07': (.272, .286),
        'WT_M09_S08': (.272, .355),
        'WT_M09_S02': (.228, .044),
        'WT_M09_S05': (.208, .607),
    }
    # Label every nonconserved center, without a rank or significance filter.
    nonconserved = set(sub.loc[sub.fate.ne('Conserved'), 'subcluster'])
    assert set(label_positions) == nonconserved and len(nonconserved) == 11
    for key, pos in label_positions.items():
        row = sub[sub.subcluster.eq(key)].iloc[0]
        label = key.replace('WT_', '').replace('_S', '-S')
        ax.annotate(label, (row['shape'], row.phase), xytext=pos, textcoords='data',
                    fontsize=6.2, color=g.INK, ha='left', va='center',
                    arrowprops={'arrowstyle': '-', 'lw': .45, 'color': '#7C8C95',
                                'shrinkA': 2, 'shrinkB': 2}, zorder=5)
    ax.set_xlim(-.006, .365)
    ax.set_ylim(-.015, .70)
    ax.set_xticks([0, .15, .30])
    ax.set_yticks([0, .25, .5])
    ax.set_xlabel('Shape distance', labelpad=2, fontsize=7)
    ax.set_ylabel('Phase distance', labelpad=3, fontsize=7)
    ax.tick_params(labelsize=6.4, pad=2)
    # Compact size key outside the data region: marker area is proportional to n.
    size_handles = [Line2D([], [], marker='o', color='none', markerfacecolor='#8B9AA3',
                    markeredgewidth=0, markersize=np.sqrt(.45*n), label=str(n))
                    for n in [20, 80, 200]]
    f.legend(handles=size_handles, title='Genes', title_fontsize=6.3,
             loc='lower left', bbox_to_anchor=(42/g.W, 1-198/g.H),
             frameon=False, ncol=3, fontsize=6.3, handlelength=1.2,
             labelspacing=.1, columnspacing=.8, borderaxespad=0)
    fate_handles = [Line2D([], [], color=g.FATE[c], marker='o', ls='none',
                         ms=3.4, label=g.FATE_LABEL[c]) for c in g.FATE]
    f.legend(handles=fate_handles, loc='upper left', bbox_to_anchor=(27/g.W, 1-275/g.H),
             frameon=False, ncol=3, fontsize=6.2, handletextpad=.3,
             handlelength=.8, columnspacing=.65, borderaxespad=0)
    # Same complete-denominator culture deletion diagnostic as the prior S3C.
    g.letter(f, 113, 186, 'C')
    g.text(f, 130, 186, 'Culture-deletion stability', fontsize=7.4)
    ax = g.axmm(f, 132, 201, 59, 63)
    scores = g.read('fate_culture_agreement_replicates.tsv')
    for metric, dy, mark, color in [('exact_agreement', -.14, 'o', '#BE7097'),
                                     ('binary_agreement', .14, 's', g.WT)]:
        groups = [scores[scores.module.eq(m)][metric].to_numpy() for m in g.MODS]
        assert all(len(v) == 30 for v in groups)
        means = [v.mean() for v in groups]
        low = [np.quantile(v, .1) for v in groups]
        high = [np.quantile(v, .9) for v in groups]
        ax.hlines(np.arange(9)+dy, low, high, color=color, lw=.75)
        ax.scatter(means, np.arange(9)+dy, s=12, c=color, marker=mark, zorder=4)
    ax.set_yticks(np.arange(9), [m[3:] for m in g.MODS])
    ax.invert_yaxis()
    ax.set_xlim(-.025, 1.045)
    ax.set_xticks([0, .5, 1])
    ax.xaxis.grid(True, color='#E7ECEF', lw=.4)
    ax.set_axisbelow(True)
    ax.set_xlabel('Label agreement', labelpad=2, fontsize=7)
    ax.tick_params(labelsize=6.4, pad=2)
    handles = [Line2D([], [], color='#BE7097', lw=.7, marker='o', ms=3, label='Detailed'),
               Line2D([], [], color=g.WT, lw=.7, marker='s', ms=3, label='Binary')]
    f.legend(handles=handles, loc='upper left', bbox_to_anchor=(130/g.W, 1-275/g.H),
             frameon=False, ncol=2, fontsize=6.4, handlelength=1.3,
             columnspacing=1.2, borderaxespad=0)
    g.finish(f, 'Supplementary_Figure_S3_Crdof_fate.pdf')
    return g.AUDIT[-1]


def s4():
    g.setup()
    f = g.page()
    audit = json.loads((plot_data()/'metadata/ddtw_reconstruction.json').read_text(encoding='utf-8'))
    assert audit['status'] == 'PASS' and audit['max_absolute_score_error'] < 1e-10
    examples = audit['examples_in_display_order']
    grid = g.read('ddtw_grid.tsv.gz')
    paths = g.read('ddtw_paths.tsv.gz')
    costs = g.read('ddtw_example_local_costs.tsv.gz')
    points = g.read('fate_centroid_curves_mu04.tsv')
    scores = g.read('fate_subclusters_mu04.tsv').set_index('subcluster')
    assert examples == ['WT_M09_S06', 'WT_M09_S07', 'WT_M09_S02', 'WT_M09_S05']
    # All four examples share the same WT parent and the same visual scales.
    g.text(f, 49, 17, 'Input trajectories', ha='center', fontsize=8)
    g.text(f, 108, 17, 'Local derivatives', ha='center', fontsize=8)
    g.text(f, 166, 17, 'DDTW alignment', ha='center', fontsize=8)
    handles = [Line2D([], [], color=g.WT, lw=.9, marker='o', ms=2.5, label='WT'),
               Line2D([], [], color=g.MUT, lw=.9, marker='o', ms=2.5, label='Crdof')]
    leg = f.legend(handles=handles, loc='upper left', bbox_to_anchor=(27/g.W, 1-25/g.H),
                   frameon=False, ncol=2, fontsize=6.5, handlelength=1.4,
                   columnspacing=1, borderaxespad=0)
    leg.get_texts()[1].set_fontstyle('italic')
    f.legend(handles=[Line2D([], [], color=g.INK, lw=.95, label='DDTW path'),
                      Line2D([], [], color='#7C8992', lw=.75, ls=(0, (3, 2)),
                             label='Identity')],
             loc='upper left', bbox_to_anchor=(84/g.W, 1-25/g.H),
             frameon=False, ncol=2, fontsize=6.3, handlelength=1.6,
             columnspacing=.8, borderaxespad=0)
    example_grid = grid[grid.subcluster.isin(examples)]
    ylim = max(abs(example_grid[['wt', 'mutant']].to_numpy().ravel()).max(), 1.5)*1.12
    dymax = abs(example_grid[['derivative_wt', 'derivative_mutant']].to_numpy().ravel()).max()*1.12
    cmap = plt.get_cmap('Blues')
    vmax = costs.local_cost.max()
    norm = Normalize(vmin=0, vmax=vmax)
    edges = np.linspace(-12/99, 24+12/99, 101)
    for i, name in enumerate(examples):
        y = 48 + 59*i
        row = scores.loc[name]
        g.letter(f, 16, y-8, chr(65+i))
        g.text(f, 27, y-8, name.replace('WT_', '').replace('_S', '-S'),
               fontweight='bold', fontsize=7.6)
        g.text(f, 52, y-8, g.FATE_LABEL[row.fate], fontsize=7.4,
               color=g.FATE[row.fate])
        g.text(f, 106, y-8, f'n={int(row.n)}', fontsize=7)
        q = grid[grid.subcluster.eq(name)].sort_values('grid_index')
        observed = points[points.subcluster.eq(name)].sort_values('hour')
        a = g.axmm(f, 27, y, 45, 32)
        for value, raw, color in [('wt', 'WT_parent', g.WT), ('mutant', 'dof_center', g.MUT)]:
            a.plot(q.t, q[value], color=color, lw=.85)
            a.scatter(observed.hour, observed[raw], s=11, color=color,
                      edgecolors='white', linewidths=.4, zorder=4)
        a.axhline(0, color='#DDE4E8', lw=.45, zorder=0)
        a.set_xlim(-.5, 24.5)
        a.set_ylim(-ylim, ylim)
        a.set_xticks(g.HOURS)
        a.set_yticks([-1.5, 0, 1.5])
        a.set_xlabel('Time (h)', fontsize=7, labelpad=2)
        a.set_ylabel('Row Z', fontsize=7, labelpad=3)
        a.tick_params(labelsize=6.4, pad=2)
        b = g.axmm(f, 86, y, 44, 32)
        b.plot(q.t, q.derivative_wt, color=g.WT, lw=.85)
        b.plot(q.t, q.derivative_mutant, color=g.MUT, lw=.85)
        b.axhline(0, color='#DDE4E8', lw=.45, zorder=0)
        b.set_xlim(-.5, 24.5)
        b.set_ylim(-dymax, dymax)
        b.set_xticks(g.HOURS)
        b.yaxis.set_major_locator(MaxNLocator(nbins=3))
        b.set_xlabel('Time (h)', fontsize=7, labelpad=2)
        b.set_ylabel('Change in row Z / h', fontsize=7, labelpad=3)
        b.tick_params(labelsize=6.4, pad=2)
        c = g.axmm(f, 151, y-1, 34, 34)
        data = costs[costs.subcluster.eq(name)]
        matrix = data.pivot(index='i_WT', columns='j_Crdof', values='local_cost').to_numpy()
        # Columns = WT, rows = Crdof. Transpose the original local-cost matrix.
        mesh = c.pcolormesh(edges, edges, matrix.T, cmap=cmap, norm=norm,
                            edgecolors='face', linewidth=.1, antialiased=False,
                            rasterized=False)
        c.plot([0, 24], [0, 24], ls=(0, (3, 2)), lw=.75, color='#7C8992', zorder=3)
        p = paths[paths.subcluster.eq(name)].sort_values('step')
        line, = c.plot(p.time_WT, p.time_Crdof, color=g.INK, lw=.95, zorder=4)
        line.set_path_effects([patheffects.Stroke(linewidth=1.8, foreground='white'),
                               patheffects.Normal()])
        c.set_xlim(0, 24)
        c.set_ylim(0, 24)
        c.set_aspect('equal')
        c.set_xticks([0, 6, 12, 24])
        c.set_yticks([0, 6, 12, 24])
        c.set_xlabel('Time in WT (h)', fontsize=7, labelpad=2)
        c.set_ylabel('Time in mutant (h)', fontsize=7, labelpad=3)
        c.tick_params(labelsize=6.4, pad=2)
        # Scores are retained at six decimals in the data, displayed to 3 here.
        label = (f'Shape  {row["shape"]:.3f} / 0.150     '
                 f'Span  {row.span:.3f} / 0.150     '
                 f'Phase  {row.phase:.3f} / 0.250')
        g.text(f, 27, y+42, label, fontsize=6.8)
    # Small shared key; no threshold clipping or row-wise color normalization.
    ca = g.axmm(f, 151, 28, 25, 2)
    cb = f.colorbar(mesh, cax=ca, orientation='horizontal')
    cb.set_ticks([0, vmax])
    cb.set_ticklabels(['0', f'{vmax:.2f}'])
    cb.ax.tick_params(labelsize=6.2, length=1.2, pad=1)
    cb.outline.set_linewidth(.4)
    cb.solids.set_rasterized(False)
    cb.solids.set_edgecolor('face')
    g.text(f, 151, 23, 'Local derivative cost', fontsize=6.3)
    g.text(f, 27, 277, 'Score / threshold; five observed time points; 100-point interpolation for calculation.',
           fontsize=6.5)
    g.finish(f, 'Supplementary_Figure_S4_DDTW_worked_examples.pdf')
    return g.AUDIT[-1]
