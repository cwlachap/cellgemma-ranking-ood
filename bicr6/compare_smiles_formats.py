#!/usr/bin/env python3
"""Amendment 7b head-to-head: LINCS-native vs RDKit canonical SMILES. Reads the two primary-scorer outputs and the two
completions files. Decision rule as pre-registered: higher median Pearson(delta_pred, truth) over 10 drugs wins; |diff|<0.005
-> LINCS-native. Usage: compare_smiles_formats.py <lincs_results_dir> <rdkit_results_dir> <lincs_comp> <rdkit_comp> <outdir>"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
L, Rr, LC, RC, OUT = map(Path, sys.argv[1:6]); OUT.mkdir(exist_ok=True)
a = pd.read_csv(L / 'per_drug.csv').set_index('drug'); b = pd.read_csv(Rr / 'per_drug.csv').set_index('drug')
sa = json.load(open(L / 'summary.json')); sb = json.load(open(Rr / 'summary.json'))
assert sa['n_draws_used'] == sb['n_draws_used'], 'draw counts differ'
pl = [json.loads(x) for x in open('prompts_bicr6.jsonl')]; pr = [json.loads(x) for x in open('prompts_bicr6_rdkit.jsonl')]
same = sorted(p['pert_id'] for p, q in zip(pl, pr) if p['tier'] == 'primary' and p['prompt'] == q['prompt'])
d = pd.DataFrame(dict(pearson_lincs=a.pearson_CellGemma, pearson_rdkit=b.pearson_CellGemma, resid_lincs=a.pearson_residual,
                      resid_rdkit=b.pearson_residual, rev_lincs=a.reversal_CellGemma, rev_rdkit=b.reversal_CellGemma,
                      exact_lincs=a.exact_hit, exact_rdkit=b.exact_hit, pearson_MDG=a.pearson_MDG))
d['identical_prompt'] = d.index.isin(same); d['diff_lincs_minus_rdkit'] = d.pearson_lincs - d.pearson_rdkit
rng = np.random.default_rng(20261204); diffs = d.diff_lincs_minus_rdkit.values
boot_mean = [diffs[rng.integers(0, len(diffs), len(diffs))].mean() for _ in range(2000)]
rng = np.random.default_rng(20261204)
boot_med = [np.median(d.pearson_lincs.values[i]) - np.median(d.pearson_rdkit.values[i]) for i in (rng.integers(0, 10, 10) for _ in range(2000))]
# determinism check on byte-identical prompts
def load(p): return {(r['pert_id'], r['draw']): r for r in map(json.loads, open(p))}
cl, cr = load(LC), load(RC)
ident = [(k, cl[k]['content'] == cr[k]['content']) for k in cl if k[0] in same and k in cr]
med_l, med_r = sa['median_pearson_CellGemma'], sb['median_pearson_CellGemma']; diff = med_l - med_r
winner = 'LINCS-native (tie rule)' if abs(diff) < 0.005 else ('LINCS-native' if diff > 0 else 'RDKit canonical')
s = dict(n_draws=sa['n_draws_used'], median_pearson_lincs=med_l, median_pearson_rdkit=med_r, median_diff_lincs_minus_rdkit=diff,
         winner=winner, eos_lincs=sa['eos_rate'], eos_rdkit=sb['eos_rate'],
         median_residual_lincs=sa['median_pearson_residual'], median_residual_rdkit=sb['median_pearson_residual'],
         ranking_agreement_lincs=sa['ranking_agreement'], ranking_agreement_rdkit=sb['ranking_agreement'],
         exact_top1_lincs=sa['exact_top1'], exact_top1_rdkit=sb['exact_top1'],
         paired_mean_diff=float(diffs.mean()), paired_mean_diff_95ci=[float(np.percentile(boot_mean, 2.5)), float(np.percentile(boot_mean, 97.5))],
         median_diff_boot_95ci=[float(np.percentile(boot_med, 2.5)), float(np.percentile(boot_med, 97.5))],
         drugs_lincs_better=int((diffs > 0).sum()), drugs_rdkit_better=int((diffs < 0).sum()),
         differing_prompt_drugs_mean_diff=float(d.loc[~d.identical_prompt, 'diff_lincs_minus_rdkit'].mean()),
         identical_prompt_drugs=same, identical_prompt_completion_matches=f"{sum(x for _, x in ident)}/{len(ident)}",
         B1_lincs=sa['B1_pearson'], B2_lincs=sa['B2_ranking'], B1_rdkit=sb['B1_pearson'], B2_rdkit=sb['B2_ranking'])
d.to_csv(OUT / 'per_drug_headtohead.csv'); (OUT / 'headtohead_summary.json').write_text(json.dumps(s, indent=2, default=str))
print(json.dumps(s, indent=2, default=str)); print(d.round(3).to_string())
