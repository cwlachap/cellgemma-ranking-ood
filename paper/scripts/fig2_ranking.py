#!/usr/bin/env python3
"""Fig 2 (v0.2). Compound ranking on the BICR6 L1000 plate (119 compounds x 16 draws; frozen Amendment-9 scorer outputs in
bicr6/fullplate/results_fullplate_119x16/). A: predicted vs measured reversal rank; B: Spearman rho with drug-bootstrap 95% CI and
permutation-null p95 for each score; C: subsample curve; D: per-compound Pearson, CellGemma vs MDG prior."""
import json, sys; sys.path.insert(0, __import__('os').path.dirname(__file__))
from common import *
from scipy.stats import spearmanr, rankdata
style(); FP = ROOT / 'bicr6/fullplate/results_fullplate_119x16'
sm = json.load(open(FP / 'summary.json')); pc = pd.read_csv(FP / 'per_compound.csv')
EGFR = ['afatinib', 'erlotinib', 'gefitinib', 'lapatinib']; HDAC = ['panobinostat', 'vorinostat']
C_E, C_H = '#d35400', '#1e8449'
fig, axs = plt.subplots(2, 2, figsize=(7.2, 6.0), gridspec_kw=dict(wspace=0.36, hspace=0.5))
# A
ax = axs[0, 0]; rx = rankdata(pc.rev_pred_primary); ry = rankdata(pc.rev_truth)
col = [C_E if d in EGFR else C_H if d in HDAC else '#95a5a6' for d in pc.drug]
ax.scatter(rx, ry, s=12, c=col, edgecolor='black', lw=0.25)
# Offsets in points, with a thin leader, so neighbouring labels do not share a corner.
OFF_A = {'vorinostat': (-16, 2, 'right', 'bottom'), 'panobinostat': (-18, -10, 'right', 'top'),
         'lapatinib': (-10, -2, 'right', 'center'), 'afatinib': (-18, 8, 'right', 'bottom'),
         'gefitinib': (-18, -4, 'right', 'top'), 'erlotinib': (-10, -4, 'right', 'center')}
for i, d in enumerate(pc.drug):
    if d in EGFR + HDAC:
        dx, dy, ha, va = OFF_A[d]
        ax.annotate(d, (rx[i], ry[i]), fontsize=5.3, xytext=(dx, dy), textcoords='offset points',
                    ha=ha, va=va,
                    arrowprops=dict(arrowstyle='-', lw=0.35, color='#555555', shrinkA=1.5, shrinkB=1.5), zorder=5)
rho = spearmanr(pc.rev_pred_primary, pc.rev_truth).correlation
ax.set_xlabel('Rank of predicted reversal score (CellGemma)'); ax.set_ylabel('Rank of measured reversal score (L1000)')
ax.set_title(f'Primary: Spearman ρ = {rho:.3f}, n = {len(pc)}', loc='left', fontsize=7.5); panel(ax, 'A', x=-0.27)
# B
ax = axs[0, 1]
rows = [('Primary\n(MDG + residual)', 'PRIMARY_MDG_plus_residual', C_CULT), ('Secondary\n(residual only)', 'SECONDARY_residual_only', C_CULT),
        ('M1: ‖residual‖₂', 'magnitude_M1_resid_l2', C_EXT), ('M2: prediction SD', 'magnitude_M2_pred_sd', C_EXT),
        ('Cross-dose oracle\n(measured, n = 113)', 'oracle_cross_dose', '#2e4053')]
for i, (lab, k, c) in enumerate(rows):
    r = sm[k]; lo, hi = r['drug_bootstrap_95ci']; y = len(rows) - 1 - i
    ax.errorbar(r['rho'], y, xerr=[[r['rho'] - lo], [hi - r['rho']]], fmt='o', color=c, ms=4, capsize=2, lw=0.9)
    ax.plot([r['null_p95']] * 2, [y - 0.3, y + 0.3], color='red', lw=1.1)
    ax.text(0.66, y, f"{r['rho']:.3f}", fontsize=6, va='center')
ax.axvline(0, color='black', lw=0.5); ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows][::-1], fontsize=6)
ax.set_xlim(-0.2, 0.75); ax.set_ylim(-0.6, 5.0); ax.set_xlabel('Spearman ρ vs measured reversal (95% drug-bootstrap CI)')
ax.plot([], [], color='red', lw=1.1, label='permutation-null\n95th pct.'); ax.legend(frameon=False, fontsize=5.6, loc='upper left', bbox_to_anchor=(0.0, 1.0), handlelength=1.2)
ax.set_title('Scores vs comparators and ceiling', loc='left'); panel(ax, 'B', x=-0.42)
# C
ax = axs[1, 0]; sc = pd.DataFrame(sm['descriptive']['subsample_curve'])
ax.fill_between(sc.n, sc.p05, sc.p95, color=C_CULT, alpha=0.2, lw=0, label='5th–95th pct. of random subsets')
ax.plot(sc.n, sc['median'], 'o-', color=C_CULT, ms=3, lw=1, label='median ρ'); ax.axhline(0, color='black', lw=0.5)
ax.axhline(sm['PRIMARY_MDG_plus_residual']['null_p95'], color='red', lw=0.8, ls='--', label='null p95 at n = 119')
a7 = sm['descriptive']['subsets']['A7_primary_10']
ax.scatter([10], [a7['primary']], marker='D', s=18, color='black', zorder=4, label='original 10-compound set')
ax.plot([8.5, 11.5], [a7['primary_null_p95']] * 2, color='black', lw=1); ax.annotate('its null p95', (11.5, a7['primary_null_p95']), fontsize=5.3, xytext=(3, -2), textcoords='offset points')
ax.set_xscale('log'); ax.set_xticks([10, 20, 50, 80, 119]); ax.set_xticklabels(['10', '20', '50', '80', '119'])
ax.set_xlabel('Number of compounds subsampled'); ax.set_ylabel('Primary Spearman ρ'); ax.legend(frameon=False, fontsize=5.6, loc='lower right')
ax.set_title('Power: n = 10 cannot detect ρ ≈ 0.2', loc='left'); panel(ax, 'C', x=-0.2)
# D
ax = axs[1, 1]
ax.scatter(pc.pearson_MDG, pc.pearson_CellGemma, s=10, c=col, edgecolor='black', lw=0.25)
lim = [min(pc.pearson_MDG.min(), pc.pearson_CellGemma.min()) - 0.02, max(pc.pearson_MDG.max(), pc.pearson_CellGemma.max()) + 0.02]
ax.plot(lim, lim, color='black', lw=0.6, ls=':'); ax.set_xlim(lim); ax.set_ylim(lim)
OFF_D = {'vorinostat': (-26, 0, 'right', 'center'), 'panobinostat': (0, 16, 'left', 'bottom'),
         'lapatinib': (-6, 4, 'right', 'bottom'), 'afatinib': (-22, 0, 'right', 'bottom'),
         'gefitinib': (4, -20, 'left', 'top'), 'erlotinib': (4, -6, 'left', 'top')}
for i, d in enumerate(pc.drug):
    if d in EGFR + HDAC:
        dx, dy, ha, va = OFF_D[d]
        ax.annotate(d, (pc.pearson_MDG[i], pc.pearson_CellGemma[i]), fontsize=5.3, xytext=(dx, dy), textcoords='offset points',
                    ha=ha, va=va,
                    arrowprops=dict(arrowstyle='-', lw=0.35, color='#555555', shrinkA=1.5, shrinkB=1.5), zorder=5)
nb = int((pc.pearson_CellGemma > pc.pearson_MDG).sum())
ax.text(0.03, 0.95, f'CellGemma > MDG in {nb}/{len(pc)}\nmedian {pc.pearson_CellGemma.median():.3f} vs {pc.pearson_MDG.median():.3f}', transform=ax.transAxes, fontsize=6.2, va='top')
ax.set_xlabel('MDG alone: corr(MDG, δ_true)'); ax.set_ylabel('Pearson Δ: corr(MDG + δ̂, δ_true)')
ax.scatter([], [], c=C_E, s=10, label='EGFR-class'); ax.scatter([], [], c=C_H, s=10, label='HDAC inhibitors'); ax.legend(frameon=False, fontsize=5.8, loc='lower right')
ax.set_title('Gene-level accuracy per compound', loc='left'); panel(ax, 'D', x=-0.2)
save(fig, 'Fig2_compound_ranking')
