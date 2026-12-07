#!/usr/bin/env python3
"""Fig 7 (v0.2). Prefix salvage (prefix_salvage/tables, re-run and byte-compared in paper/reverify/prefix_salvage_rerun).
A/B: SW 900 DepMap-uncorrected input (54 capped draws, 14 drugs, 4 capped draws pooled per drug), medians over drugs vs prefix length N.
C/D: Hs 766T Tahoe input (8 drugs, k matched per drug): capped vs EOS draws truncated to the same N."""
import sys; sys.path.insert(0, __import__('os').path.dirname(__file__))
from common import *
style(); T = ROOT / 'prefix_salvage/tables'
pr = pd.read_csv(T / 'primary_curve_summary.csv'); u = pr[pr.group == 'SW900_uncorrected_capped'].copy()
hs = pd.read_csv(T / 'hs766t_matched_summary.csv'); pj = __import__('json').load(open(T / 'summary_stats.json'))
ceil = pj['ceiling_first4_full']
def xn(df):
    full = df.N == 'full'; d = df[~full].copy(); d['x'] = d.N.astype(int); return d, df[full].iloc[0]
fig, axs = plt.subplots(1, 4, figsize=(10.4, 2.9), gridspec_kw=dict(wspace=0.55))
NS = __import__('json').load(open(PAPER / 'data/new_sections_stats.json'))['prefix']['uncorrected_capped_by_N']['100']
d, f = xn(u)
for ax, col, cv, lab in [(axs[0], 'pearson_delta_med', ceil['pearson_delta'], 'Pearson Δ'), (axs[1], 'pearson_resid_med', ceil['pearson_resid'], 'Residual r')]:
    ax.plot(d.x, d[col], 'o-', color=C_EXT, ms=2.5, lw=1, label='capped prefix (first N genes)')
    ax.scatter([5000], [f[col]], marker='s', color=C_EXT, s=14, zorder=3); ax.annotate(f'full\n{f[col]:.3f}', (5000, f[col]), fontsize=5.3, xytext=(-30, -3), textcoords='offset points')
    ax.axhline(cv, color=C_CULT, ls='--', lw=0.9, label=f'clean ceiling (EOS, k=4) {cv:.3f}')
    if col == 'pearson_delta_med': ax.axhline(ceil['MDG_only'], color='black', ls=':', lw=0.9, label=f"MDG prior alone {ceil['MDG_only']:.3f}")
    ax.axvspan(100, 300, color='grey', alpha=0.15, lw=0)
    ax.set_xscale('log'); ax.set_xlabel('Prefix length N (signed genes)'); ax.set_ylabel(lab + ' (median, 14 drugs)')
    ax.legend(frameon=False, fontsize=5.2, loc='lower left')
axs[0].set_ylim(0.15, 0.56); axs[1].set_ylim(0, 0.25)
axs[0].set_title('SW 900 (off-distribution)', loc='left', fontsize=8)
axs[0].text(0.97, 0.97, f"N = 100: paired per-drug median\n(Δ − MDG) = {NS['delta_minus_MDG_med']:.3f} (Wilcoxon p = {NS['delta_minus_MDG_wilcoxon_p']:.2f});\nthe prefix does not beat MDG", transform=axs[0].transAxes, ha='right', va='top', fontsize=5.0); axs[1].set_title('Drug-specific part', loc='left', fontsize=8)
panel(axs[0], 'A', x=-0.3); panel(axs[1], 'B', x=-0.3)
d, f = xn(hs)
for ax, c1, c2, c3, lab in [(axs[2], 'capped_pearson_delta', 'EOS_sameN_pearson_delta', 'EOS_full_pearson_delta', 'Pearson Δ'),
                            (axs[3], 'capped_pearson_resid', 'EOS_sameN_pearson_resid', 'EOS_full_pearson_resid', 'Residual r')]:
    ax.plot(d.x, d[c1], 'o-', color=C_ORAL, ms=2.5, lw=1, label='capped draws, first N')
    ax.plot(d.x, d[c2], 'o-', color=C_CULT, ms=2.5, lw=1, label='EOS draws, first N')
    ax.axhline(f[c3], color=C_CULT, ls='--', lw=0.8, label=f'EOS full length {f[c3]:.3f}')
    if c1 == 'capped_pearson_delta': ax.axhline(hs.MDG_only.iloc[0], color='black', ls=':', lw=0.9, label=f'MDG prior alone {hs.MDG_only.iloc[0]:.3f}')
    ax.set_xscale('log'); ax.set_xlabel('Prefix length N (signed genes)'); ax.set_ylabel(lab + ' (median, 8 drugs)'); ax.legend(frameon=False, fontsize=5.2, loc='lower left' if c1 == 'capped_pearson_delta' else 'upper left')
axs[2].set_ylim(0.25, 0.45); axs[3].set_ylim(0.0, 0.2)
axs[2].set_title('Hs 766T (in-distribution)', loc='left', fontsize=8); axs[3].set_title('Capped ≠ degraded', loc='left', fontsize=8)
panel(axs[2], 'C', x=-0.3); panel(axs[3], 'D', x=-0.3)
save(fig, 'Fig7_prefix_salvage')
