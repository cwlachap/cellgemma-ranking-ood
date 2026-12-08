#!/usr/bin/env python3
"""Fig 3. Output length and gene duplication: terminated vs capped draws.
A: tokens generated per draw, all standard-protocol draws (paper/data/master_draws.csv).
B: repeated-gene mentions per draw, by Source class and outcome.
C: unique-gene accumulation along the output for every E1 draw (raw completions_oral_identity.jsonl).
D: tokens vs repeated genes for every standard draw."""
import json, sys; sys.path.insert(0, __import__('os').path.dirname(__file__))
from common import *
from scipy.stats import mannwhitneyu
style(); d = standard()
INDIST = SW900_TAHOE + ['Hs_766T_tahoe_k20_v2', 'BICR6_l1000_level3']
d['prof'] = d.baseline.map(base_profile)
tissue_mask = d.prof.isin(ORAL_TISSUE + NONORAL_TISSUE) & d.experiment.isin(['E1_oral_identity', 'E3_ribo_depletion', 'E4_transform'])
d['cls'] = np.where(d.baseline.isin(INDIST), 'cult', np.where(tissue_mask, 'tissue', 'other'))
fig = plt.figure(figsize=(7.4, 6.2)); gs = fig.add_gridspec(2, 2, hspace=0.5, wspace=0.35)

ax = fig.add_subplot(gs[0, 0]); bins = np.logspace(np.log10(5), np.log10(9000), 45)
ax.hist([d[d.eos].tokens, d[~d.eos].tokens], bins=bins, stacked=True, color=['#27ae60', '#c0392b'],
        label=[f'terminated (EOS), n={int(d.eos.sum())}', f'hit cap, n={int((~d.eos).sum())}'], edgecolor='black', lw=0.2)
ax.set_xscale('log'); ax.set_yscale('log'); ax.axvline(8192, color='black', ls='--', lw=0.7)
ax.set_ylim(0.6, 3e4); ax.text(7600, 1.6e4, '8,192-token cap ', fontsize=6, va='top', ha='right')
ax.set_xlabel('Tokens generated per draw'); ax.set_ylabel('Draws'); ax.legend(frameon=False, loc='upper left', fontsize=6)
ax.set_title(f'All standard-protocol draws (n={len(d)})', loc='left'); panel(ax, 'A', x=-0.2)

ax = fig.add_subplot(gs[0, 1])
groups = [('Cultured\n(in-distr.)\nterminated', d[(d.cls == 'cult') & d.eos], '#27ae60'),
          ('Cultured\n(in-distr.)\ncapped', d[(d.cls == 'cult') & ~d.eos], '#2c3e50'),
          ('Primary\ntissue*\ncapped', d[(d.cls == 'tissue') & ~d.eos], C_ORAL),
          ('Primary\ntissue*\nterminated', d[(d.cls == 'tissue') & d.eos], '#f5b041')]
rng = np.random.default_rng(0)
for i, (lab, g, c) in enumerate(groups):
    v = g.dup_gene.values
    ax.boxplot(v, positions=[i], widths=0.55, showfliers=False, medianprops=dict(color='black'), boxprops=dict(lw=0.7), whiskerprops=dict(lw=0.7), capprops=dict(lw=0.7))
    ax.scatter(i + rng.uniform(-0.2, 0.2, len(v)), v, s=3, color=c, alpha=0.5, lw=0, zorder=3)
    ax.text(i, -230, f'n={len(v)}\nmed {np.median(v):.0f}', ha='center', va='top', fontsize=6)
ax.set_xticks(range(4)); ax.set_xticklabels([g[0] for g in groups], fontsize=6.2); ax.set_ylim(-60, max(g[1].dup_gene.max() for g in groups) + 100)
ax.tick_params(axis='x', pad=22)
ax.set_ylabel('Repeated-gene mentions per draw\n(signed genes − distinct genes)')
p = mannwhitneyu(groups[2][1].dup_gene, groups[1][1].dup_gene).pvalue
ax.set_title('Duplication by Source class and outcome', loc='left'); panel(ax, 'B', x=-0.22)

ax = fig.add_subplot(gs[1, 0])
e1 = [json.loads(l) for l in open(ROOT / 'oral_identity_test/completions_oral_identity.jsonl')]
for r in e1:
    genes = [t[1:] for t in r['content'].split() if t[:1] in '+-' and len(t) > 1]
    seen, cum = set(), []
    for g in genes: seen.add(g); cum.append(len(seen))
    b = r['baseline']; c = C_CULT if b == 'SW900_tahoe' else (C_ORAL if b in ORAL_TISSUE else C_NON)
    ax.plot(np.arange(1, len(cum)+1), cum, color=c, lw=0.6 if b != 'SW900_tahoe' else 1.2, alpha=0.7, zorder=3 if b == 'SW900_tahoe' else 2)
    if r['stop_type'] == 'eos': ax.scatter(len(cum), cum[-1], color=c, s=12, edgecolor='black', lw=0.4, zorder=4)
ax.plot([0, 4096], [0, 4096], color='grey', ls=':', lw=0.6)
ax.text(2600, 3000, 'no repeats', rotation=0, fontsize=6, color='grey')
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([], [], color=C_CULT, lw=1.2, label='SW 900 (6 draws)'), Line2D([], [], color=C_ORAL, lw=0.8, label='oral tissue (24)'),
                   Line2D([], [], color=C_NON, lw=0.8, label='non-oral tissue (18)'),
                   Line2D([], [], marker='o', ls='', color='white', mec='black', label='EOS emitted')], frameon=False, loc='upper left')
ax.set_xlabel('Position in output (signed-gene index)'); ax.set_ylabel('Distinct genes emitted so far')
ax.set_title('E1: unique-gene accumulation per draw', loc='left'); panel(ax, 'C', x=-0.2)

ax = fig.add_subplot(gs[1, 1])
for cls, c, lab in [('other', C_EXT, 'other Sources (external bulk, patient, hybrids, variants)'), ('tissue', C_ORAL, 'primary tissue* (E1, E3, E4)'), ('cult', C_CULT, 'in-distribution cultured line')]:
    g = d[d.cls == cls]
    ax.scatter(g.tokens, g.dup_gene + 1, s=5, color=c, alpha=0.5, lw=0, label=f'{lab} (n={len(g)})')
ax.set_xscale('log'); ax.set_yscale('log'); ax.axvline(8192, color='black', ls='--', lw=0.7)
ax.set_xlabel('Tokens generated per draw'); ax.set_ylabel('Repeated-gene mentions + 1')
ax.set_ylim(0.6, 2e5); ax.legend(frameon=False, loc='upper left', fontsize=5.6, markerscale=2)
ax.set_title('Every draw: length vs duplication', loc='left'); panel(ax, 'D', x=-0.2)
fig.text(0.5, 0.005, f'*Primary tissue includes original, ribo/MT-depleted and transformed tissue Sources (E1, E3, E4).\nPanel B omits the {int((d.cls == "other").sum())} draws from other Sources (shown in D).', ha='center', fontsize=6, style='italic')
save(fig, 'Fig3_length_and_duplication')
json.dump(dict(mwu_tissuecap_vs_cultcap=p, groups={g[0].replace('\n', ' '): dict(n=len(g[1]), median=float(g[1].dup_gene.median()), q25=float(g[1].dup_gene.quantile(.25)), q75=float(g[1].dup_gene.quantile(.75))) for g in groups}),
          open(PAPER / 'data/fig3_stats.json', 'w'), indent=1)
print(open(PAPER / 'data/fig3_stats.json').read())
