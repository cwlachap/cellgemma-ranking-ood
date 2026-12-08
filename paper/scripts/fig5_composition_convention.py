#!/usr/bin/env python3
"""Fig 5 (v0.2). A: ribosomal vs MT share; B: termination vs ribosomal genes in top 1,000; C: termination vs nearest-Tahoe-line Kendall tau
(paper/data/source_table.csv); D: construction-convention benchmark from dok_convention_audit/benchmark_47_lines_loo.csv."""
import json
import sys; sys.path.insert(0, __import__('os').path.dirname(__file__))
from common import *
from scipy.stats import spearmanr
style(); t = pd.read_csv(PAPER / 'data/source_table.csv'); t = t[t.n > 0]
FAM = {'cultured': (C_CULT, 'Tahoe cultured line (SW 900)', 'o'), 'oral': (C_ORAL, 'oral tissue (orig./variants)', 'o'),
       'nonoral': (C_NON, 'non-oral tissue (orig./variants)', 'o'), 'ext_cultured_DOK': (C_EXT, 'DOK, external bulk variants', 's'),
       'ext_cultured_SW900': ('#34495e', 'SW 900, DepMap bulk (raw / calibrated)', 's'), 'DOK_SW900_mix': (C_PAT, 'DOK/SW 900 splice & mixtures', '^')}
fig, axs4 = plt.subplots(2, 2, figsize=(7.2, 6.2), gridspec_kw=dict(wspace=0.38, hspace=0.62)); axs = [axs4[0, 0], axs4[0, 1], axs4[1, 0]]
ax = axs[0]; e1 = t[(t.experiment == 'E1') | (t.source == 'DOK_lenadj_corr_tahoecal')]
for _, r in e1.iterrows():
    c, lab, m = FAM[r.family]
    ax.scatter(100*r.ribo_share, 100*r.MT_share, color=c, marker=m, s=34, edgecolor='black', lw=0.4, zorder=3)
    nm = LABEL.get(r.source, r.source).replace(' (TS)', '').replace('DOK_lenadj_corr_tahoecal', 'DOK (Tahoe-cal.)').replace(' (Tahoe DMSO)', '').replace('Normal oral epith. (GSE211630)', 'GSE211630')
    OFF = {'TS_lung_basal': (-38, 5), 'TS_tongue_basal': (-44, -10), 'gingiva_keratinocyte_normal': (4, 5), 'skin_epidermis_keratinocyte': (4, -2),
           'SW900_tahoe': (7, 6), 'DOK_lenadj_corr_tahoecal': (8, -10), 'GSE211630_normal_epi': (-20, 6)}
    ax.annotate(f'{nm} {r.eos}/{r.n}', (100*r.ribo_share, 100*r.MT_share), fontsize=5.2, xytext=OFF.get(r.source, (4, 2)), textcoords='offset points')
ax.scatter(2.29, 0.83, marker='*', s=70, color='gold', edgecolor='black', lw=0.4, zorder=4); ax.annotate('Tahoe 47-line median', (2.29, 0.83), fontsize=5.2, xytext=(5, 24), textcoords='offset points', arrowprops=dict(arrowstyle='-', lw=0.4, color='grey'))
ax.set_xlabel('Ribosomal protein genes, % of counts'); ax.set_ylabel('Mitochondrial genes, % of counts')
ax.set_xlim(-1.5, 40); ax.set_ylim(-1.5, 10.5); ax.set_title('Composition (EOS/n)', loc='left'); panel(ax, 'A', x=-0.25)
for ax, col, xl in [(axs[1], 'ribo_in_top1000', 'Ribosomal genes in Source top 1,000'), (axs[2], 'nearest_tau', 'Nearest-Tahoe-line Kendall τ')]:
    for fam, (c, lab, m) in FAM.items():
        g = t[t.family == fam]
        ax.scatter(g[col], g.eos_rate, s=8 + 3*g.n.clip(upper=60), color=c, marker=m, alpha=0.75, edgecolor='black', lw=0.3, label=lab)
    ax.set_xlabel(xl); ax.set_ylabel('Fraction of draws terminating'); ax.set_ylim(-0.06, 1.06)
rho_r = spearmanr(t.ribo_in_top1000, t.eos_rate); rho_t = spearmanr(t.nearest_tau, t.eos_rate)
axs[1].set_title('Ribosomal load', loc='left'); axs[1].text(0.97, 0.75, f'Spearman ρ = {rho_r.statistic:.2f}', transform=axs[1].transAxes, ha='right', fontsize=6.5); panel(axs[1], 'B', x=-0.25)
axs[2].axvspan(0.398, 0.426, color='grey', alpha=0.25, lw=0); axs[2].text(0.44, 0.3, 'DOK-set gap\n(0.398 to 0.426);\n0.426 is a self-match\nlevel, not a general\nthreshold (see D)', fontsize=5, ha='left')
axs[2].set_title('Similarity to a Tahoe line', loc='left'); axs[2].text(0.97, 0.66, f'Spearman ρ = {rho_t.statistic:.2f} (this 67-row table)\n0.35–0.49 across Source sets;\npooled by distinct Source 0.35', transform=axs[2].transAxes, ha='right', fontsize=5.6); panel(axs[2], 'C', x=-0.25)
h, l = axs[2].get_legend_handles_labels()
lg = fig.legend(h, l, loc='lower center', ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.06), fontsize=6)
for hh in lg.legend_handles: hh.set_sizes([25])
fig.text(0.5, -0.085, 'Marker area in B and C scales with number of draws (n = 1 to 56).', fontsize=5.8, style='italic', ha='center')
# ---- D: construction-convention benchmark (dok_convention_audit, 47 Tahoe lines, leave-one-out platform factor) ----
ax = axs4[1, 1]; bm = pd.read_csv(ROOT / 'dok_convention_audit/benchmark_47_lines_loo.csv')
cols = [('raw_self', 'DepMap, uncalibrated\nvs own Tahoe line', C_EXT), ('lenbug_self', 'DepMap, wrong convention\n(× length) vs own line', C_NON),
        ('cal_self', 'DepMap, correct convention\nvs own Tahoe line', C_CULT), ('cal_nearest_other', 'DepMap, correct convention\nvs nearest OTHER line', '#5d6d7e'),
        ('tahoe_line_vs_nearest_other_tahoe', 'Tahoe line vs nearest\nOTHER Tahoe line', '#2e4053')]
for i, (c, lab, col) in enumerate(cols):
    v = bm[c].values; ax.boxplot(v, positions=[i], widths=0.5, showfliers=False, medianprops=dict(color='black'), boxprops=dict(lw=0.6), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6))
    ax.scatter(i + np.random.default_rng(i).uniform(-0.17, 0.17, len(v)), v, s=6, color=col, alpha=0.8, edgecolor='none', zorder=3)
    ax.text(i, 0.6, f'{(v >= 0.426).sum()}/{len(v)}\n≥ 0.426', ha='center', fontsize=5.5)
ax.axhline(0.426, color='grey', ls='--', lw=0.7); ax.text(-0.35, 0.434, 'τ = 0.426', fontsize=5.5, ha='left', color='grey')
ax.set_xticks(range(len(cols))); ax.set_xticklabels([c[1] for c in cols], rotation=40, ha='right', fontsize=5.3)
ax.set_ylim(0, 0.66); ax.set_ylabel('Kendall τ (Source vs Tahoe line Source)'); ax.set_title('Convention, not identity (47 lines, LOO)', loc='left'); panel(ax, 'D', x=-0.25)
save(fig, 'Fig4_composition_and_convention')
json.dump(dict(n_sources=len(t), spearman_ribo=[rho_r.statistic, rho_r.pvalue], spearman_tau=[rho_t.statistic, rho_t.pvalue],
               max_tau_capping_dokfix=float(t[(t.experiment == 'E2') & (t.eos == 0)].nearest_tau.max()),
               min_tau_eos_dokfix=float(t[(t.experiment == 'E2') & (t.eos_rate >= 0.5)].nearest_tau.min()),
               max_tau_tissue=float(t[t.family.isin(['oral', 'nonoral'])].nearest_tau.max())), open(PAPER / 'data/fig4_stats.json', 'w'), indent=1)
print(open(PAPER / 'data/fig4_stats.json').read())
