#!/usr/bin/env python3
"""Fig 5. Rescue attempts: ribosomal/MT depletion (E3, partial run) and four tissue-to-culture transforms (E4).
A: termination rate per condition with Wilson 95% CI, oral and skin shown separately; in-batch SW 900 anchors.
B: morphology of every tissue-derived draw that did terminate vs in-batch SW 900 anchor draws.
C: nearest-Tahoe-line Kendall tau of every transformed/depleted Source (paper/data/source_table.csv)."""
import json, sys; sys.path.insert(0, __import__('os').path.dirname(__file__))
from common import *
style(); d = standard(); t = pd.read_csv(PAPER / 'data/source_table.csv'); S = json.load(open(PAPER / 'data/stats_summary.json'))
d['prof'] = d.baseline.map(base_profile); d['variant'] = d.baseline.str.split('__').str[1]
ORAL3 = ['TS_tongue_basal', 'TS_tongue_squamous', 'gingiva_keratinocyte_normal']; SKIN = ['skin_epidermis_keratinocyte']
fig = plt.figure(figsize=(7.6, 5.6)); gs = fig.add_gridspec(2, 2, width_ratios=[1.25, 1], hspace=0.5, wspace=0.45)
ax = fig.add_subplot(gs[:, 0])
VN = {'a_ribo_removed': 'ribo removed', 'b_MT_removed': 'MT removed', 'c_both_removed': 'ribo + MT removed', 'd_downweighted': 'ribo/MT down-weighted to Tahoe share',
      'pb_k10': 'pseudobulk k=10', 'pb_k50': 'pseudobulk k=50', 'requant_len': 'requantify by gene length', 'renorm_curve': 'renormalised curve (no-op on Source)', 'combo': 'combination'}
rows = [('Controls (in-batch SW 900 anchors)', None)]
for exp, b, lab in [('E1_oral_identity', 'SW900_tahoe', 'SW 900, E1 batch'), ('E3_ribo_depletion', 'anchor_SW_900_tahoe', 'SW 900, E3 batch'),
                    ('E4_transform', 'anchor_SW_900_tahoe', 'SW 900 pooled, E4 batch'), ('E4_transform', 'SW900_k20single', 'SW 900 single k=20, E4 batch')]:
    rows.append((lab, [(d[(d.experiment == exp) & (d.baseline == b)], C_CULT)]))
rows.append(('Untransformed tissue (E1)', None))
rows.append(('tongue ×2 + gingiva | skin', [(d[(d.experiment == 'E1_oral_identity') & d.baseline.isin(ORAL3)], C_ORAL), (d[(d.experiment == 'E1_oral_identity') & d.baseline.isin(SKIN)], C_NON)]))
rows.append(('E3: ribo/MT depletion (partial, 43/102)', None))
for v in ['a_ribo_removed', 'b_MT_removed', 'c_both_removed', 'd_downweighted']:
    g = d[(d.experiment == 'E3_ribo_depletion') & (d.variant == v)]
    rows.append((VN[v], [(g[g.prof.isin(ORAL3)], C_ORAL), (g[g.prof.isin(SKIN)], C_NON)]))
rows.append(('E4: tissue-to-culture transforms', None))
for v in ['pb_k10', 'pb_k50', 'requant_len', 'renorm_curve', 'combo']:
    g = d[(d.experiment == 'E4_transform') & (d.variant == v)]
    rows.append((VN[v], [(g[g.prof.isin(ORAL3)], C_ORAL), (g[g.prof.isin(SKIN)], C_NON)]))
y = 0; yt, yl, bold = [], [], []
for lab, groups in rows[::-1]:
    if groups is None:
        yt.append(y); yl.append(lab); bold.append(True); y += 1; continue
    for j, (g, c) in enumerate(groups):
        k, n = int(g.eos.sum()), len(g); e, lo, hi = err(k, n); off = 0 if len(groups) == 1 else (0.17 if j == 0 else -0.17)
        ax.errorbar(k/n, y + off, xerr=e, fmt='o', color=c, ms=3.5, capsize=1.8, lw=0.8, mec='black', mew=0.3)
        ax.text(1.03, y + off, f'{k}/{n}', fontsize=5.6, va='center', color=c, transform=ax.get_yaxis_transform())
    yt.append(y); yl.append(lab); bold.append(False); y += 1
ax.set_yticks(yt); ax.set_yticklabels(yl, fontsize=6.2); ax.set_ylim(-0.7, y - 0.3); ax.set_xlim(-0.03, 1.03)
for tl, b in zip(ax.get_yticklabels(), bold):
    if b: tl.set_fontweight('bold')
for yy, b in zip(yt, bold):
    if b: ax.axhline(yy, color='grey', lw=0.4, ls=':')
ax.set_xlabel('Fraction of draws terminating (Wilson 95% CI)')
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([], [], marker='o', ls='', color=C_ORAL, mec='black', label='oral (tongue ×2, gingiva)'), Line2D([], [], marker='o', ls='', color=C_NON, mec='black', label='skin (non-oral)'),
                   Line2D([], [], marker='o', ls='', color=C_CULT, mec='black', label='SW 900 anchor')], frameon=False, fontsize=5.8, ncol=3, loc='upper center', bbox_to_anchor=(0.45, -0.07))
E4 = S['E4']
ax.set_title(f"All transformed tissue: {E4['transformed_all']['eos']}/{E4['transformed_all']['n']} vs untransformed {E4['originals_same4']['eos']}/{E4['originals_same4']['n']} (Fisher p = {E4['fisher_transformed_vs_orig']:.2f})", loc='right', fontsize=7)
panel(ax, 'A', x=-0.75, y=1.02)

ax = fig.add_subplot(gs[0, 1])
anc = d[d.experiment.isin(['E1_oral_identity', 'E3_ribo_depletion', 'E4_transform']) & d.baseline.isin(SW900_TAHOE)]
ax.scatter(anc.tokens, anc.dup_gene + 1, color=C_CULT, s=14, alpha=0.8, edgecolor='black', lw=0.3, label=f'SW 900 anchors, all EOS (n={len(anc)})')
st = d[d.experiment.isin(['E1_oral_identity', 'E3_ribo_depletion', 'E4_transform']) & d.eos & ~d.baseline.isin(SW900_TAHOE)]
for _, r in st.iterrows():
    c = C_ORAL if r.prof in ORAL_TISSUE else C_NON
    ax.scatter(r.tokens, r.dup_gene + 1, color=c, marker='D', s=20, edgecolor='black', lw=0.4, zorder=3)
ax.scatter([], [], color=C_ORAL, marker='D', edgecolor='black', label='tissue stop, oral'); ax.scatter([], [], color=C_NON, marker='D', edgecolor='black', label='tissue stop, skin')
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(7, 12000); ax.axvline(8192, color='black', ls='--', lw=0.6)
ax.set_xlabel('Tokens generated'); ax.set_ylabel('Repeated genes + 1'); ax.legend(frameon=False, fontsize=5.6, loc='upper left')
ax.set_title(f'The {len(st)} tissue-derived stops (E1/E3/E4)', loc='left'); panel(ax, 'B', x=-0.3)

ax = fig.add_subplot(gs[1, 1]); tv = t[t.family.isin(['oral', 'nonoral'])]
order = ['original', 'a_ribo_removed', 'b_MT_removed', 'c_both_removed', 'd_downweighted', 'pb_k10', 'pb_k50', 'requant_len', 'renorm_curve', 'combo']
for i, v in enumerate(order):
    g = tv[tv.variant == v]
    ax.scatter(np.full(len(g), i) + np.random.default_rng(i).uniform(-0.15, 0.15, len(g)), g.nearest_tau, s=12,
               c=[C_ORAL if f == 'oral' else C_NON for f in g.family], edgecolor='black', lw=0.3)
sw = t[t.source.isin(['SW900_tahoe', 'SW900_k20single'])]
ax.axhline(0.847, color=C_CULT, lw=0.7); ax.text(9.6, 0.86, 'SW 900 pooled 0.847', fontsize=5.5, ha='right', color=C_CULT)
ax.axhline(0.521, color=C_CULT, lw=0.7, ls='--'); ax.text(9.6, 0.535, 'SW 900 single k=20 0.521', fontsize=5.5, ha='right', color=C_CULT)
ax.axhspan(0.398, 0.426, color='grey', alpha=0.3, lw=0); ax.text(9.6, 0.44, 'DOK-set gap 0.398–0.426 (≈ self-match level, Fig. 5D)', fontsize=5.5, ha='right')
ax.set_xticks(range(len(order))); ax.set_xticklabels(['orig.', 'ribo−', 'MT−', 'both−', 'down-wt', 'pb10', 'pb50', 'requant', 'renorm', 'combo'], rotation=45, fontsize=6)
ax.set_ylim(0, 0.92); ax.set_ylabel('Nearest-Tahoe-line Kendall τ'); ax.set_title('No variant approaches a Tahoe line', loc='left'); panel(ax, 'C', x=-0.3)
save(fig, 'Fig5_rescue_attempts')
