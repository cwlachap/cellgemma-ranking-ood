#!/usr/bin/env python3
"""Amendment 7 BICR6 scoring. Logic copied from a6_panel/score_a6_panel.py (frozen), adapted to the l1000 decoder and
BICR6 Level 3 truth. Usage: score_bicr6.py <completions.jsonl> <outdir> [tier]"""
import json, sys, hashlib
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr, pearsonr
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
from decoder_l1000_np import reconstruct, GENES, GIDX, MDG
R = Path(__file__).resolve().parents[1]  # repo root
COMP = Path(sys.argv[1]); OUT = Path(sys.argv[2]); OUT.mkdir(exist_ok=True); TIER = sys.argv[3] if len(sys.argv) > 3 else 'primary'
SEED = 20261204; NPERM = 20000; NBOOT = 2000
z = np.load(HERE / 'bicr6_truth_l1000_level3.npz'); assert list(z['genes']) == GENES
ctrl = z['ctrl']; TR = dict(zip(z['sig_ids'], z['truth']))
P = [json.loads(l) for l in open(HERE / 'prompts_bicr6_rdkit.jsonl')]; P = [p for p in P if TIER == 'all' or p['tier'] == TIER]
DRUGS = sorted(p['pert_id'] for p in P); SIG = {p['pert_id']: p['sig_id'] for p in P}; CONC = {p['pert_id']: p['concentration'] for p in P}
T = {d: TR[SIG[d]] for d in DRUGS}; n = len(DRUGS)
sig = pd.read_csv(R / 'two_arm/inputs/progression_signature.csv'); sigv = np.full(len(GENES), np.nan)
for g, d in zip(sig.gene.astype(str).str.upper(), sig.direction):
    if g in GIDX: sigv[GIDX[g]] = float(d)
SM = np.isfinite(sigv)
def rev(v): return float(-spearmanr(v[SM], sigv[SM]).statistic)
recs = [json.loads(l) for l in COMP.read_text(encoding='utf-8').splitlines() if l.strip()]
by = {d: sorted([r for r in recs if r['baseline'] == 'BICR6_l1000_level3' and r['pert_id'] == d and r['concentration'] == CONC[d]], key=lambda r: r['draw']) for d in DRUGS}
nmax = 0
while nmax < 32 and all(any(r['draw'] == nmax for r in by[d]) for d in DRUGS): nmax += 1
assert nmax > 0, 'no complete draws'
use = {d: [r for r in by[d] if r['draw'] < nmax] for d in DRUGS}
RES = {d: np.stack([reconstruct([r['content']], ctrl)[0] for r in use[d]]) for d in DRUGS}
qc = pd.DataFrame([dict(drug=d, n=len(use[d]), eos=sum(r['stop_type'] == 'eos' for r in use[d]),
                        median_tokens=float(np.median([r['tokens_predicted'] for r in use[d]])),
                        median_signed_genes=float(np.median([sum(len(x) for x in __import__('decoder_l1000_np').parse_genes(r['content'])) for r in use[d]]))) for d in DRUGS])
qc.to_csv(OUT / 'generation_qc.csv', index=False)
trev = {d: rev(T[d]) for d in DRUGS}
def score(k):
    pred = {d: MDG + RES[d][:k].mean(0) for d in DRUGS}
    pc = {d: pearsonr(pred[d], T[d])[0] for d in DRUGS}; pm = {d: pearsonr(MDG, T[d])[0] for d in DRUGS}
    pr = {d: pearsonr(pred[d] - MDG, T[d] - MDG)[0] for d in DRUGS}
    cr = {d: rev(pred[d]) for d in DRUGS}; return pred, pc, pm, pr, cr
pred, pc, pm, pr, cr = score(nmax)
df = pd.DataFrame(dict(drug=DRUGS, concentration=[CONC[d] for d in DRUGS], sig_id=[SIG[d] for d in DRUGS],
                       pearson_CellGemma=[pc[d] for d in DRUGS], pearson_MDG=[pm[d] for d in DRUGS],
                       pearson_residual=[pr[d] for d in DRUGS], reversal_CellGemma=[cr[d] for d in DRUGS], reversal_truth=[trev[d] for d in DRUGS]))
df['CG_beats_MDG'] = df.pearson_CellGemma > df.pearson_MDG
M = np.array([[pearsonr(pred[a], T[b])[0] for b in DRUGS] for a in DRUGS])
df['top1_truth'] = [DRUGS[int(np.argmax(M[i]))] for i in range(n)]; df['exact_hit'] = df.top1_truth == df.drug
df['own_truth_rank'] = [int((M[i] > M[i, i]).sum() + 1) for i in range(n)]
df.to_csv(OUT / 'per_drug.csv', index=False); pd.DataFrame(M, index=DRUGS, columns=DRUGS).to_csv(OUT / 'pred_vs_truth_matrix.csv')
rng = np.random.default_rng(SEED)
agree = spearmanr(df.reversal_CellGemma, df.reversal_truth).statistic
cgv = df.reversal_CellGemma.values; tv = df.reversal_truth.values
null_agree = np.array([spearmanr(cgv, tv[rng.permutation(n)]).statistic for _ in range(NPERM)])
med_cg = float(np.median(df.pearson_CellGemma)); med_mdg = float(np.median(df.pearson_MDG))
rng = np.random.default_rng(SEED); null_med = np.array([np.median(M[np.arange(n), rng.permutation(n)]) for _ in range(NPERM)])
B1 = bool(med_cg > med_mdg and med_cg > np.quantile(null_med, 0.95)); B2 = bool(agree > 0 and agree > np.quantile(null_agree, 0.95))
sat = []
for p in (8, 16, 32):
    if p > nmax: continue
    _, pcp, _, prp, crp = score(p)
    sat.append(dict(draws=p, median_pearson_CellGemma=float(np.median(list(pcp.values()))), median_pearson_residual=float(np.median(list(prp.values()))),
                    ranking_agreement_vs_truth=spearmanr([crp[d] for d in DRUGS], [trev[d] for d in DRUGS]).statistic))
pd.DataFrame(sat).to_csv(OUT / 'saturation.csv', index=False)
rng = np.random.default_rng(SEED); bmed = []; bagree = []
for _ in range(NBOOT):
    prb = {d: MDG + RES[d][rng.integers(0, nmax, nmax)].mean(0) for d in DRUGS}
    bmed.append(np.median([pearsonr(prb[d], T[d])[0] for d in DRUGS]))
    bagree.append(spearmanr([rev(prb[d]) for d in DRUGS], [trev[d] for d in DRUGS]).statistic)
# noise context (truth only)
TRm = pd.read_csv(HERE / 'bicr6_signatures.tsv', sep='\t', dtype=str)
xd = []
for d in DRUGS:
    s = TRm[(TRm.cmap_name == d) & (TRm.qc_pass == '1')]
    ids = dict(zip(s.pert_idose, s.sig_id))
    if '1.11 uM' in ids and '10 uM' in ids: xd.append(dict(drug=d, pearson_1uM_vs_10uM=pearsonr(TR[ids['1.11 uM']], TR[ids['10 uM']])[0]))
dm = z['dmso']; loo = [dm[i] - np.delete(dm, i, 0).mean(0) for i in range(len(dm))]
summary = dict(n_drugs=n, n_draws_used=nmax, eos_rate=float(qc.eos.sum() / qc.n.sum()), median_tokens=float(qc.median_tokens.median()),
    median_pearson_CellGemma=med_cg, median_pearson_MDG=med_mdg, shuffled_drug_null_median_p95=float(np.quantile(null_med, 0.95)),
    median_pearson_residual=float(df.pearson_residual.median()), cg_beats_mdg_n=int(df.CG_beats_MDG.sum()),
    ranking_agreement=float(agree), ranking_agreement_MDG='undefined (constant) -> 0', ranking_null_p95=float(np.quantile(null_agree, 0.95)),
    exact_top1=int(df.exact_hit.sum()), B1_pearson=B1, B2_ranking=B2, A7_PASS=bool(B1 and B2),
    bootstrap_median_pearson_95ci=[float(np.percentile(bmed, 2.5)), float(np.percentile(bmed, 97.5))],
    bootstrap_ranking_agreement_95ci=[float(np.nanpercentile(bagree, 2.5)), float(np.nanpercentile(bagree, 97.5))],
    signature_genes_in_l1000_space=int(SM.sum()),
    noise_cross_dose_pearson=xd, noise_truth_sd_median=float(np.median([T[d].std() for d in DRUGS])), noise_dmso_loo_sd_median=float(np.median([v.std() for v in loo])),
    completions_sha256=hashlib.sha256(COMP.read_bytes()).hexdigest())
(OUT / 'summary.json').write_text(json.dumps(summary, indent=2, default=str)); print(json.dumps(summary, indent=2, default=str))
print(df.drop(columns=['sig_id']).round(3).to_string())
