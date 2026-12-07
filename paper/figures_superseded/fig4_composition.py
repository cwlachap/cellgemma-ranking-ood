#!/usr/bin/env python3
import json
"""Fig 4. Compositional axis vs termination. Input: paper/data/source_table.csv (build_source_table.py).
A: ribosomal vs mitochondrial count share (E1 Sources, SW 900, Tahoe-calibrated DOK; Tahoe 50-line medians from ribo_depletion_test/REPORT.md).
B: termination rate vs ribosomal genes in the Source top 1,000 (every Source variant with >=1 standard draw).
C: termination rate vs nearest-Tahoe-line Kendall tau (same Sources)."""
import sys; sys.path.insert(0, __import__('os').path.dirname(__file__))
from common import *
from scipy.stats import spearmanr
style(); t = pd.read_csv(PAPER / 'data/source_table.csv'); t = t[t.n > 0]
FAM = {'cultured': (C_CULT, 'Tahoe cultured line (SW 900)', 'o'), 'oral': (C_ORAL, 'oral tissue (orig./variants)', 'o'),
       'nonoral': (C_NON, 'non-oral tissue (orig./variants)', 'o'), 'ext_cultured_DOK': (C_EXT, 'DOK, external bulk variants', 's'),
       'ext_cultured_SW900': ('#34495e', 'SW 900, DepMap bulk (raw / calibrated)', 's'), 'DOK_SW900_mix': (C_PAT, 'DOK/SW 900 splice & mixtures', '^')}
fig, axs = plt.subplots(1, 3, figsize=(7.8, 3.2), gridspec_kw=dict(wspace=0.45))
ax = axs[0]; e1 = t[(t.experiment == 'E1') | (t.source == 'DOK_lenadj_corr_tahoecal')]
for _, r in e1.iterrows():
    c, lab, m = FAM[r.family]
    ax.scatter(100*r.ribo_share, 100*r.MT_share, color=c, marker=m, s=34, edgecolor='black', lw=0.4, zorder=3)
    nm = LABEL.get(r.source, r.source).replace(' (TS)', '').replace('DOK_lenadj_corr_tahoecal', 'DOK (Tahoe-cal.)').replace(' (Tahoe DMSO)', '').replace('Normal oral epith. (GSE211630)', 'GSE211630')
    OFF = {'TS_lung_basal': (-38, 5), 'TS_tongue_basal': (-14, -12), 'gingiva_keratinocyte_normal': (4, 5), 'skin_epidermis_keratinocyte': (4, -2),
           'SW900_tahoe': (4, 4), 'DOK_lenadj_corr_tahoecal': (5, -9), 'GSE211630_normal_epi': (-20, 6)}
    ax.annotate(f'{nm} {r.eos}/{r.n}', (100*r.ribo_share, 100*r.MT_share), fontsize=5.2, xytext=OFF.get(r.source, (4, 2)), textcoords='offset points')
ax.scatter(2.29, 0.83, marker='*', s=70, color='gold', edgecolor='black', lw=0.4, zorder=4); ax.annotate('Tahoe 50-line median', (2.29, 0.83), fontsize=5.2, xytext=(6, 10), textcoords='offset points')
ax.set_xlabel('Ribosomal protein genes, % of counts'); ax.set_ylabel('Mitochondrial genes, % of counts')
ax.set_xlim(-1, 40); ax.set_ylim(-0.5, 10.5); ax.set_title('Composition (EOS/n)', loc='left'); panel(ax, 'A', x=-0.25)
for ax, col, xl in [(axs[1], 'ribo_in_top1000', 'Ribosomal genes in Source top 1,000'), (axs[2], 'nearest_tau', 'Nearest-Tahoe-line Kendall τ')]:
    for fam, (c, lab, m) in FAM.items():
        g = t[t.family == fam]
        ax.scatter(g[col], g.eos_rate, s=8 + 3*g.n.clip(upper=60), color=c, marker=m, alpha=0.75, edgecolor='black', lw=0.3, label=lab)
    ax.set_xlabel(xl); ax.set_ylabel('Fraction of draws terminating'); ax.set_ylim(-0.06, 1.06)
rho_r = spearmanr(t.ribo_in_top1000, t.eos_rate); rho_t = spearmanr(t.nearest_tau, t.eos_rate)
axs[1].set_title('Ribosomal load', loc='left'); axs[1].text(0.97, 0.75, f'Spearman ρ = {rho_r.statistic:.2f}', transform=axs[1].transAxes, ha='right', fontsize=6.5); panel(axs[1], 'B', x=-0.25)
axs[2].axvspan(0.398, 0.426, color='grey', alpha=0.25, lw=0); axs[2].text(0.44, 0.3, 'gap between\nlargest capping\n(0.398) and smallest\nterminating (0.426)\nτ in dok_fix set', fontsize=5, ha='left')
axs[2].set_title('Similarity to a Tahoe line', loc='left'); axs[2].text(0.97, 0.75, f'Spearman ρ = {rho_t.statistic:.2f}', transform=axs[2].transAxes, ha='right', fontsize=6.5); panel(axs[2], 'C', x=-0.25)
h, l = axs[2].get_legend_handles_labels()
lg = fig.legend(h, l, loc='lower center', ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.14), fontsize=6)
for hh in lg.legend_handles: hh.set_sizes([25])
fig.text(0.66, -0.2, 'Marker area in B and C scales with number of draws (n = 1 to 56).', fontsize=5.8, style='italic')
save(fig, 'Fig4_composition_axis')
json.dump(dict(n_sources=len(t), spearman_ribo=[rho_r.statistic, rho_r.pvalue], spearman_tau=[rho_t.statistic, rho_t.pvalue],
               max_tau_capping_dokfix=float(t[(t.experiment == 'E2') & (t.eos == 0)].nearest_tau.max()),
               min_tau_eos_dokfix=float(t[(t.experiment == 'E2') & (t.eos_rate >= 0.5)].nearest_tau.min()),
               max_tau_tissue=float(t[t.family.isin(['oral', 'nonoral'])].nearest_tau.max())), open(PAPER / 'data/fig4_stats.json', 'w'), indent=1)
print(open(PAPER / 'data/fig4_stats.json').read())
