#!/usr/bin/env python3
"""Fig 2. Termination (EOS before the 8,192-token cap) by Source baseline.
A: matched oral identity test (E1): 7 primary-tissue Sources + SW 900, Celecoxib & Rapamycin 5.0 uM, 3 draws each.
B: all standard-protocol draws in the project grouped by how the Source was built (paper/data/master_draws.csv).
C: per-drug termination of two in-distribution cultured lines (A6 panel, 32 draws/drug) vs pooled E1 tissue.
Error bars: Wilson 95% CI. Tests: two-sided Fisher exact."""
import json, sys; sys.path.insert(0, __import__('os').path.dirname(__file__))
from common import *
style(); d = standard(); S = json.load(open(PAPER / 'data/stats_summary.json'))
fig = plt.figure(figsize=(7.4, 7.6)); gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.15], width_ratios=[1, 1.05], hspace=0.55, wspace=0.62)

# ---- A
ax = fig.add_subplot(gs[0, :]); e1 = d[d.experiment == 'E1_oral_identity']
order = ['SW900_tahoe'] + ORAL_TISSUE + NONORAL_TISSUE
col = [C_CULT] + [C_ORAL]*4 + [C_NON]*3
for i, (b, c) in enumerate(zip(order, col)):
    g = e1[e1.baseline == b]; k, n = int(g.eos.sum()), len(g); e, lo, hi = err(k, n)
    ax.bar(i, k/n, color=c, width=0.7, edgecolor='black', lw=0.5)
    ax.errorbar(i, k/n, yerr=e, color='black', capsize=2.5, lw=0.8)
    ax.text(i, hi + 0.03, f'{k}/{n}', ha='center', fontsize=7)
ax.set_xticks(range(len(order))); SHORT = {'SW900_tahoe': 'SW 900\n(Tahoe DMSO)', 'TS_tongue_basal': 'Tongue\nbasal (TS)', 'TS_tongue_squamous': 'Tongue\nsquamous (TS)',
  'gingiva_keratinocyte_normal': 'Gingival\nkeratinocyte', 'GSE211630_normal_epi': 'Normal oral\nepithelium\n(GSE211630)',
  'TS_lung_basal': 'Lung\nbasal (TS)', 'TS_lung_AT2': 'Lung\nAT2 (TS)', 'skin_epidermis_keratinocyte': 'Skin\nkeratinocyte'}
ax.set_xticklabels([SHORT[b] for b in order], rotation=0, fontsize=6.3)
ax.set_ylabel('Fraction of draws terminating\n(EOS before 8,192 tokens)'); ax.set_ylim(0, 1.18); ax.set_xlim(-0.6, len(order)-0.4)
ax.axvline(0.5, color='grey', lw=0.6, ls=':'); ax.axvline(4.5, color='grey', lw=0.6, ls=':')
ax.text(0, 1.12, 'cultured', ha='center', fontsize=7, color=C_CULT, fontweight='bold')
ax.text(2.5, 1.12, 'oral primary tissue', ha='center', fontsize=7, color=C_ORAL, fontweight='bold')
ax.text(6, 1.12, 'non-oral primary tissue', ha='center', fontsize=7, color=C_NON, fontweight='bold')
E1 = S['E1']
ax.text(7.45, 0.62, f"SW 900 vs pooled tissue: {E1['sw900']['eos']}/{E1['sw900']['n']} vs {E1['tissue_all']['eos']}/{E1['tissue_all']['n']},\nFisher p = {E1['fisher_sw900_vs_tissue']:.1e}\n"
        f"oral vs non-oral tissue: {E1['oral']['eos']}/{E1['oral']['n']} vs {E1['nonoral']['eos']}/{E1['nonoral']['n']},\nFisher p = {E1['fisher_oral_vs_nonoral']:.2f}",
        ha='right', va='center', fontsize=6.5, bbox=dict(fc='white', ec='grey', lw=0.5))
ax.set_title('E1: matched comparison (Celecoxib + Rapamycin, 5.0 uM, 3 draws each; one batch)', loc='left')
panel(ax, 'A', x=-0.07)

# ---- B
ax = fig.add_subplot(gs[1, 0])
rows = [
 ('In-distribution cultured line', None, None),
 # Pooled Tahoe SW 900 Source (τ = 0.847): anchor + E1 label + the E2 splice that reuses that Source.
 # Excludes SW900_k20single (τ = 0.521, six draws). Matches the manuscript 483/530, not SW900_TAHOE (535).
 ('SW 900, pooled Tahoe DMSO Source', d[d.baseline.isin(['anchor_SW_900_tahoe', 'SW900_tahoe', 'splice_SW900src_DOKmg'])], C_CULT),
 ('Hs 766T, Tahoe DMSO pseudobulk', d[d.baseline == 'Hs_766T_tahoe_k20_v2'], C_CULT),
 ('BICR6 (HNSCC), L1000 DMSO', d[d.baseline == 'BICR6_l1000_level3'], C_CULT),
 ('Primary tissue / patient scRNA-seq', None, None),
 ('Oral tissue (4 profiles, E1)', d[(d.experiment == 'E1_oral_identity') & d.baseline.isin(ORAL_TISSUE)], C_ORAL),
 ('Non-oral tissue (3 profiles, E1)', d[(d.experiment == 'E1_oral_identity') & d.baseline.isin(NONORAL_TISSUE)], C_NON),
 ('Oral lesion patients (4 profiles)', d[d.baseline.isin(PATIENT)], C_PAT),
 ('Cultured line, external bulk profile', None, None),
 ('SW 900, DepMap TPM (uncorrected)', d[d.baseline == 'anchor_SW_900'], C_EXT),
 ('SW 900, DepMap + Tahoe calibration', d[d.baseline == 'anchor_SW_900_depmap_tahoecal'], C_EXT),
 ('NCI-H596, DepMap TPM (uncorrected)', d[d.baseline == 'anchor_NCI-H596'], C_EXT),
 ('DOK, GEO bulk (uncalibrated)', d[d.baseline.isin(['DOK_lenadj', 'DOK_lenadj_corr', 'DOK_GSE224317_counts'])], C_EXT),
 ('DOK, Tahoe-calibrated variants', d[d.baseline.str.startswith('DOK') & d.baseline.str.contains('tahoecal') & ~d.baseline.str.contains('hybrid')], C_EXT),
 ('Model-card example', None, None),
 ('A549 Tahoe control cell 0, Panobinostat 0.5 uM', d[d.baseline == 'card_example_A549_tahoe_cell0'], C_EXT),
]
y = 0; yt, yl, bold = [], [], []
for lab, g, c in rows[::-1]:
    if g is None:
        yt.append(y); yl.append(lab); bold.append(True); y += 1; continue
    k, n = int(g.eos.sum()), len(g); e, lo, hi = err(k, n)
    ax.errorbar(k/n, y, xerr=e, fmt='o', color=c, ms=4, capsize=2, lw=0.8, mec='black', mew=0.4)
    ax.text(1.04, y, f'{k}/{n}', fontsize=6.3, va='center', transform=ax.get_yaxis_transform())
    yt.append(y); yl.append(lab); bold.append(False); y += 1
ax.set_yticks(yt); ax.set_yticklabels(yl, fontsize=6.3); ax.set_ylim(-0.7, y-0.3)
for t, b in zip(ax.get_yticklabels(), bold):
    if b: t.set_fontweight('bold'); t.set_fontsize(6.6)
for yy_, b in zip(yt, bold):
    if b: ax.axhline(yy_, color='grey', lw=0.4, ls=':')
ax.set_xlim(-0.03, 1.03); ax.set_xlabel('Fraction of draws terminating (Wilson 95% CI)')
ax.set_title('All standard-protocol draws, by Source construction', loc='left', x=-0.9)
panel(ax, 'B', x=-1.02)

# ---- C
ax = fig.add_subplot(gs[1, 1]); a6 = d[d.experiment == 'E5_a6_panel']
pd_ = a6.groupby(['drug', 'baseline']).eos.mean().unstack()
pd_ = pd_.sort_values('anchor_SW_900_tahoe'); drugs = list(pd_.index)
yy = np.arange(len(drugs))
ax.scatter(pd_['anchor_SW_900_tahoe'], yy, color=C_CULT, s=16, label='SW 900 (Tahoe)', zorder=3, edgecolor='black', lw=0.3)
ax.scatter(pd_['Hs_766T_tahoe_k20_v2'], yy, color='white', s=16, label='Hs 766T (Tahoe)', zorder=3, edgecolor=C_CULT, lw=1)
for drug, mk in [('Celecoxib', 'D'), ('Rapamycin', 's')]:
    g = d[(d.experiment == 'E1_oral_identity') & (d.baseline != 'SW900_tahoe') & (d.drug == drug)]
    ax.scatter(g.eos.mean(), drugs.index(drug), marker=mk, color=C_ORAL, s=22, zorder=4, edgecolor='black', lw=0.3,
               label=f'E1 tissue, {drug} ({int(g.eos.sum())}/{len(g)})')
ax.set_yticks(yy); ax.set_yticklabels([x.replace(' (hydrochloride)', '') for x in drugs], fontsize=6.3)
ax.set_xlim(-0.05, 1.05); ax.set_xlabel('Fraction terminating (32 draws per drug)')
ax.legend(loc='lower left', bbox_to_anchor=(-0.08, -0.3), ncol=2, frameon=False, fontsize=6, handletextpad=0.3, columnspacing=0.8)
ax.set_title('In-distribution lines: drug dependence (A6 panel)', loc='left')
panel(ax, 'C', x=-0.3)
save(fig, 'Fig3_termination_by_baseline')
