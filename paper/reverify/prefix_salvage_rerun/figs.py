"""Figures for REPORT.md. Every panel reads a CSV in tables/ (built by arm_truth.py, arm_tissue.py, arm_bridge.py, summarize.py)."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from lib import NGRID
plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False})
def save(fig, name):
    from matplotlib.ticker import FixedLocator, NullLocator, FixedFormatter
    for a in fig.axes:
        if a.get_xscale() == 'log':
            lo, hi = a.get_xlim(); t = [x for x in [25, 50, 100, 200, 400, 800, 1500, 4000] if lo <= x <= hi]
            a.xaxis.set_major_locator(FixedLocator(t)); a.xaxis.set_major_formatter(FixedFormatter([str(x) for x in t])); a.xaxis.set_minor_locator(NullLocator())
    fig.tight_layout(); fig.savefig(f'figs/{name}.png', dpi=300); fig.savefig(f'figs/{name}.pdf'); plt.close(fig)

p = pd.read_csv('tables/truth_pooled.csv'); p['margin'] = p.pearson_resid - p.mm_pearson_resid
num = lambda g: g[g.N != 'full'].assign(Nn=lambda d: d.N.astype(int))
# ---- Fig 1: accuracy vs truncation, SW 900 uncorrected capped (k=4) vs clean ceiling
fig, ax = plt.subplots(1, 3, figsize=(10, 3.2))
for a, m, lab in zip(ax, ['pearson_delta', 'pearson_resid', 'margin'], ['Pearson Δ (pred vs exact truth)', 'Residual Pearson (res vs truth−MDG)', 'Drug-specific margin (matched − mismatched resid r)']):
    for grp, col, ls, name in [('SW900_uncorrected_capped', 'C3', '-', 'capped (uncorrected SW 900), prefix N'),
                               ('SW900_uncorrected_capped_tahoectrl', 'C3', ':', 'same, decoded w/ Tahoe ctrl'),
                               ('SW900_tahoe_EOS_first4', 'C0', '-', 'clean EOS (Tahoe baseline), prefix N')]:
        g = num(p[p.group == grp]); q = g.groupby('Nn')[m].quantile([.25, .5, .75]).unstack()
        a.plot(q.index, q[0.5], color=col, ls=ls, marker='o', ms=2.5, label=name)
        if ls == '-': a.fill_between(q.index, q[0.25], q[0.75], color=col, alpha=.15)
    full = p[(p.group == 'SW900_tahoe_EOS_first4') & (p.N == 'full')][m].median()
    a.axhline(full, color='C0', ls='--', lw=1, label=f'clean full-length ceiling (k=4) {full:.3f}')
    if m == 'pearson_delta':
        mdg = p[(p.group == 'SW900_tahoe_EOS_first4') & (p.N == 'full')].MDG_only.median(); a.axhline(mdg, color='k', ls='--', lw=1, label=f'MDG prior only {mdg:.3f}')
    if m == 'pearson_resid':
        g = num(p[p.group == 'SW900_uncorrected_capped']); a.plot(sorted(g.Nn.unique()), g.groupby('Nn').mm_pearson_resid.median(), color='grey', ls='-.', lw=1, label='capped vs wrong-drug truth')
    a.axhline(0, color='k', lw=.4); a.set_xscale('log'); a.set_xlabel('truncation length N (signed genes emitted)'); a.set_title(lab, fontsize=8)
ax[0].legend(fontsize=6, frameon=False, loc='lower left'); ax[1].legend(fontsize=6, frameon=False, loc='upper right')
fig.suptitle('Fig 1. SW 900 with exact Tahoe truth: capped (uncorrected-input) draws truncated at N vs clean draws. 14 drugs, 4 draws pooled per drug; median and IQR across drugs', fontsize=8)
save(fig, 'fig1_accuracy_vs_truncation_sw900')

# ---- Fig 2: capping with in-distribution input (Hs 766T matched k; SW 900 in-panel)
fig, ax = plt.subplots(1, 3, figsize=(10, 3.2))
for a, m, lab in zip(ax[:2], ['pearson_delta', 'pearson_resid'], ['Pearson Δ', 'Residual Pearson']):
    for grp, col in [('Hs766T_capped_matchedk', 'C3'), ('Hs766T_EOS_matchedk', 'C0')]:
        g = num(p[p.group == grp]); q = g.groupby('Nn')[m].quantile([.25, .5, .75]).unstack()
        a.plot(q.index, q[0.5], color=col, marker='o', ms=2.5, label=grp.replace('_matchedk', '') + ' (prefix N)'); a.fill_between(q.index, q[0.25], q[0.75], color=col, alpha=.15)
    if m == 'pearson_delta': a.axhline(p[p.group == 'Hs766T_EOS_matchedk'].MDG_only.median(), color='k', ls='--', lw=1, label='MDG prior only')
    a.set_xscale('log'); a.set_xlabel('N'); a.set_title(f'Hs 766T (8 drugs, k matched per drug): {lab}', fontsize=8); a.legend(fontsize=6, frameon=False)
ip = pd.read_csv('tables/sw900_inpanel_capped_vs_eos.csv'); ip = ip[ip.drug != 'Erlotinib']
for d, g in ip.groupby('drug'):
    g = g[g.N != 'full'].assign(Nn=lambda x: x.N.astype(int))
    l, = ax[2].plot(g.Nn, g.capped_resid, marker='o', ms=2, label=f'{d} (capped n={g.n_capped.iloc[0]})'); ax[2].axhline(g.eos_resid.iloc[0], color=l.get_color(), ls='--', lw=.8)
ax[2].set_xscale('log'); ax[2].set_xlabel('N'); ax[2].set_title('SW 900 Tahoe input, same prompt: single-draw resid r\ncapped prefix (solid) vs EOS full (dashed)', fontsize=8); ax[2].legend(fontsize=5.5, frameon=False)
fig.suptitle('Fig 2. When the input is in-distribution, capped draws are not degraded: capping per se is not what destroys the signal', fontsize=8)
save(fig, 'fig2_capping_with_good_input')

# ---- Fig 3: degeneracy
c = pd.read_csv('tables/degeneracy_curves_all.csv')
groups = [('tissue_raw_capped', 'C1'), ('tissue_transformed_capped', 'C4'), ('patient_or_DOK_capped', 'C5'), ('SW900_uncorrected_capped', 'C3'), ('Hs766T_capped', 'C2')]
fig, ax = plt.subplots(1, 3, figsize=(10, 3.2))
for gname, col in groups:
    g = c[c.group == gname]
    for a, m in zip(ax[:2], ['cum_dup', 'novel_win50']):
        q = g.groupby('pos')[m].quantile([.25, .5, .75]).unstack(); a.plot(q.index, q[0.5], color=col, label=f'{gname} (n={g[g.pos==0].shape[0]})'); a.fill_between(q.index, q[0.25], q[0.75], color=col, alpha=.12)
ax[0].set_title('cumulative duplicate-gene rate', fontsize=8); ax[1].set_title('novel-gene rate, 50-gene window', fontsize=8)
for a in ax[:2]: a.set_xlabel('position (signed genes emitted)')
ax[1].axhline(.8, color='k', ls=':', lw=.8); ax[1].axhline(.5, color='k', ls=':', lw=.8); ax[0].legend(fontsize=5.5, frameon=False)
b = pd.read_csv('tables/bridge_per_draw.csv'); b = b[(b.N == 50) & b.capped]
kinds = ['tissue_raw', 'tissue_transformed', 'patient_or_DOK', 'SW900_uncorrected', 'Hs766T_A6', 'SW900_tahoe_A6']
data = [b[b.kind == k].onset80.dropna() for k in kinds]
ax[2].boxplot(data, orientation="horizontal", tick_labels=[f'{k} (n={len(d)})' for k, d in zip(kinds, data)], flierprops=dict(ms=2)); ax[2].set_xlabel('onset (novel rate < 0.8 in 50-gene window)')
ax[2].axvline(200, color='C0', ls='--', lw=.8); ax[2].set_title('degeneracy onset per capped draw', fontsize=8)
fig.suptitle('Fig 3. Where capped generations degenerate (all capped draws; tissue has no truth)', fontsize=8)
save(fig, 'fig3_degeneracy_onset')

# ---- Fig 4: reproducibility & drug specificity
r = pd.read_csv('tables/reproducibility_specificity.csv')
fig, ax = plt.subplots(1, 2, figsize=(8, 3.2))
for a, m, lab in zip(ax, ['jaccard_med', 'resid_r_med'], ['signed-gene Jaccard of prefixes', 'Pearson of decoded residuals']):
    for cls, col in [('cultured_SW900_A6_EOS', 'C0'), ('tissue_raw_same_profile', 'C1'), ('tissue_transformed_same_profile', 'C4'), ('tissue_raw_cross_profile', 'C7')]:
        for sd, ls in [(True, '-'), (False, '--')]:
            g = r[(r.cls == cls) & (r.same_drug == sd)]; a.plot(g.N, g[m], color=col, ls=ls, marker='o', ms=2, label=f'{cls} | {"same" if sd else "different"} drug')
    a.set_xscale('log'); a.set_xlabel('prefix length N'); a.set_title(lab, fontsize=8)
ax[0].legend(fontsize=5.5, frameon=False)
fig.suptitle('Fig 4. Draw-to-draw reproducibility (solid: same drug) vs drug specificity (dashed: other drug), median over draw pairs', fontsize=8)
save(fig, 'fig4_reproducibility_specificity')

# ---- Fig 5: bridge
bs = pd.read_csv('tables/bridge_summary.csv'); cr = pd.read_csv('tables/bridge_celrap_only_rank.csv')
fig, ax = plt.subplots(1, 3, figsize=(10, 3.2))
sel = [('SW900_tahoe_A6', False, 'C0', 'SW 900 Tahoe EOS (LOO)'), ('SW900_uncorrected', True, 'C3', 'SW 900 uncorrected capped'), ('Hs766T_A6', True, 'C2', 'Hs 766T capped'),
       ('tissue_raw', True, 'C1', 'tissue raw capped'), ('tissue_transformed', True, 'C4', 'tissue transformed capped'), ('patient_or_DOK', True, 'C5', 'patient/DOK capped')]
for k, cp, col, name in sel:
    g = bs[(bs.kind == k) & (bs.capped == cp)]; h = cr[(cr.kind == k) & (cr.capped == cp)]
    ax[0].plot(h.N, h.true_rank14_celrap_only, color=col, marker='o', ms=2, label=name)
    if g.n_celrap.max() >= 8: ax[1].plot(g.N, g.cel_vs_rap_acc, color=col, marker='o', ms=2, label=name)
    ax[2].plot(g.N, g.sign_agree_MDG_med, color=col, marker='o', ms=2, label=name)
ax[0].axhline(7.5, color='k', ls=':', lw=.8); ax[0].set_ylabel('mean rank of true drug among 14 (1 = best)'); ax[0].set_title('drug identification vs SW 900 consensus\n(Celecoxib & Rapamycin draws only)', fontsize=8)
ax[1].axhline(.5, color='k', ls=':', lw=.8); ax[1].set_title('Celecoxib-vs-Rapamycin identification accuracy', fontsize=8)
ax[2].axhline(.5, color='k', ls=':', lw=.8); ax[2].set_title('emitted sign agrees with sign(MDG prior)', fontsize=8)
for a in ax: a.set_xscale('log'); a.set_xlabel('prefix length N')
ax[0].invert_yaxis(); ax[2].legend(fontsize=5.5, frameon=False)
fig.suptitle('Fig 5. Bridge: tissue prefixes carry the model\'s drug identity (relative to its cultured-line output) but not the drug-response prior structure', fontsize=8)
save(fig, 'fig5_bridge_drug_identity_prior')
print('ok')
