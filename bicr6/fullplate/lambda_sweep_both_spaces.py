#!/usr/bin/env python3
"""Round-3 audit items 2a + 3 (no new GPU). Same completions/decoder as score_fullplate.py / score_landmark978.py.
2a: lambda sweep of rev(lambda*MDG + mean_residual) vs rev(truth) in BOTH the decoder (full) space and the landmark-978 space.
3 : Spearman of rev(PRIMARY_c) vs ||residual_c|| (M1) and vs M2 across the 119 compounds, both spaces; also vs rev(SECONDARY)."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr, rankdata
HERE = Path(__file__).resolve().parent; B6 = HERE.parent; sys.path.insert(0, str(B6))
from decoder_l1000_np import reconstruct, GENES, GIDX, MDG
R = Path(__file__).resolve().parents[2]  # repo root
SEED = 20261204; NPERM = 20000
gi = pd.read_csv(B6 / 'geneinfo_beta.txt', sep='\t')
lm_all = [str(s).upper() for s in gi.loc[gi.feature_space == 'landmark', 'gene_symbol']]
LM = np.zeros(len(GENES), dtype=bool)
for g in lm_all:
    if g in GIDX: LM[GIDX[g]] = True
z = np.load(B6 / 'bicr6_truth_l1000_level3.npz'); assert list(z['genes']) == GENES
ctrl = z['ctrl']; TR = dict(zip(z['sig_ids'], z['truth']))
P = [json.loads(l) for l in open(B6 / 'prompts_bicr6_rdkit.jsonl')]
DRUGS = sorted(p['pert_id'] for p in P); SIG = {p['pert_id']: p['sig_id'] for p in P}; CONC = {p['pert_id']: p['concentration'] for p in P}
T = {d: TR[SIG[d]] for d in DRUGS}; n = len(DRUGS)
sig = pd.read_csv(R / 'two_arm/inputs/progression_signature.csv')
sigv = np.full(len(GENES), np.nan)
for g, d in zip(sig.gene.astype(str).str.upper(), sig.direction):
    if g in GIDX: sigv[GIDX[g]] = float(d)
SM_full = np.isfinite(sigv); SM_lm = SM_full & LM
recs = []
for f in [B6 / 'completions_bicr6_rdkit.jsonl', B6 / 'completions_bicr6_fullplate.jsonl']:
    if f.exists(): recs += [json.loads(l) for l in f.read_text(encoding='utf-8').splitlines() if l.strip()]
by = {}
for d in DRUGS:
    rr = {}
    for r in recs:
        if r['baseline'] == 'BICR6_l1000_level3' and r['pert_id'] == d and r['concentration'] == CONC[d] and r['draw'] not in rr: rr[r['draw']] = r
    by[d] = rr
assert all(k in by[d] for d in DRUGS for k in range(16))
res = {d: np.stack([reconstruct([by[d][k]['content']], ctrl)[0] for k in range(16)]).mean(0) for d in DRUGS}
print('reconstructed', flush=True)
def rev_masked(v, SM): return float(-spearmanr(v[SM], sigv[SM]).statistic)
rho = lambda x, y: float(spearmanr(x, y).statistic)
def perm_p(x, y, k=NPERM, seed=SEED):
    rng = np.random.default_rng(seed); rx = rankdata(x); ry = rankdata(y)
    rx = (rx - rx.mean()) / rx.std(); ry = (ry - ry.mean()) / ry.std(); obs = float(np.mean(rx * ry))
    nl = np.array([float(np.mean(rx * ry[rng.permutation(len(y))])) for _ in range(k)])
    return obs, float((1 + (np.abs(nl) >= abs(obs)).sum()) / (k + 1))
spaces = {'decoder_full': (SM_full, np.ones(len(GENES), bool)), 'landmark978': (SM_lm, LM)}
lams = np.round(np.arange(0, 1.0001, 0.05), 2)
out = {'lambda': lams.tolist()}; res_json = {}
for name, (SM, GM) in spaces.items():
    rvT = np.array([rev_masked(T[d], SM) for d in DRUGS])
    curve = [rho(np.array([rev_masked(l * MDG + res[d], SM) for d in DRUGS]), rvT) for l in lams]
    out['rho_' + name] = curve
    rvP = np.array([rev_masked(MDG + res[d], SM) for d in DRUGS]); rvS = np.array([rev_masked(res[d], SM) for d in DRUGS])
    M1 = np.array([np.linalg.norm(res[d][GM]) for d in DRUGS]); M2 = np.array([(MDG + res[d])[GM].std() for d in DRUGS])
    M1s = np.array([np.linalg.norm(res[d][SM]) for d in DRUGS])
    ratio = np.median([np.linalg.norm(MDG[SM]) / np.linalg.norm(res[d][SM]) for d in DRUGS])
    r = {}
    for lab, x in [('PRIMARY_vs_M1_resid_l2', M1), ('PRIMARY_vs_M2_pred_sd', M2), ('PRIMARY_vs_resid_l2_on_signature_genes', M1s)]:
        o, p = perm_p(rvP, x); r[lab] = dict(spearman=rho(rvP, x), perm_p_two_sided=p)
    o, p = perm_p(rvP, rvS); r['PRIMARY_vs_SECONDARY'] = dict(spearman=rho(rvP, rvS), perm_p_two_sided=p)
    o, p = perm_p(rvS, M1); r['SECONDARY_vs_M1_resid_l2'] = dict(spearman=rho(rvS, M1), perm_p_two_sided=p)
    o, p = perm_p(M1, rvT); r['M1_vs_truth_rev'] = dict(spearman=rho(M1, rvT), perm_p_two_sided=p)
    o, p = perm_p(M1s, rvT); r['resid_l2_on_signature_genes_vs_truth_rev'] = dict(spearman=rho(M1s, rvT), perm_p_two_sided=p)
    o, p = perm_p(rvP, rvT); r['PRIMARY_vs_truth_rev'] = dict(spearman=rho(rvP, rvT), perm_p_two_sided=p)
    r['median_MDG_over_resid_norm_on_signature_genes'] = float(ratio); r['n_signature_genes'] = int(SM.sum())
    res_json[name] = r
pd.DataFrame(out).to_csv(HERE / 'lambda_sweep_both_spaces.csv', index=False)
pd.DataFrame(out).to_csv(R / 'paper/data/lambda_sweep_both_spaces.csv', index=False)
for d in (HERE / 'landmark978', R / 'paper/data'):
    json.dump(res_json, open(d / ('primary_vs_residual_magnitude.json'), 'w'), indent=2)
print(json.dumps(res_json, indent=2)); print(pd.DataFrame(out).to_string())
