#!/usr/bin/env python3
"""SECONDARY SENSITIVITY (Amendment 10 / CGP-11), NOT the A9 verdict scorer: identical to score_fullplate.py except reconstruct = l1000 first-mention dedup (+ optional sign clamp). A9 verdict stands under score_fullplate.py.
Amendment 9 (C1-FP) scorer: BICR6 full-plate reversal-ranking test. Frozen before any full-plate result was seen.
Usage: score_fullplate.py <outdir> [--tier all|primary] [--maxdraw 16] [--secondary-file completions_bicr6_fullplate.jsonl]
Reversal / reconstruct / truth logic is copied from ../score_bicr6_rdkit.py (A7 frozen scorer)."""
import json, sys, hashlib, argparse
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr, pearsonr, rankdata, norm
HERE = Path(__file__).resolve().parent; B6 = HERE.parent; sys.path.insert(0, str(B6))
from decoder_l1000_np import GENES, GIDX, MDG, parse_genes
import functools
from decoder_l1000_np_dedup_clamp import reconstruct as _recon_dc
R = Path(__file__).resolve().parents[2]  # repo root
ap = argparse.ArgumentParser(); ap.add_argument('out'); ap.add_argument('--tier', default='all'); ap.add_argument('--maxdraw', type=int, default=16)
ap.add_argument('--secondary-file', default=str(B6 / 'completions_bicr6_fullplate.jsonl')); ap.add_argument('--minconf', type=int, default=8); ap.add_argument('--variant', default='dedup_clamp', choices=['dedup','dedup_clamp'])
a = ap.parse_args(); reconstruct = functools.partial(_recon_dc, clamp=(a.variant == 'dedup_clamp')); OUT = Path(a.out); OUT.mkdir(parents=True, exist_ok=True)
SEED = 20261204; BSEED = 20261205; NPERM = 20000; NBOOT = 10000
z = np.load(B6 / 'bicr6_truth_l1000_level3.npz'); assert list(z['genes']) == GENES
ctrl = z['ctrl']; TR = dict(zip(z['sig_ids'], z['truth']))
P = [json.loads(l) for l in open(B6 / 'prompts_bicr6_rdkit.jsonl')]; P = [p for p in P if a.tier == 'all' or p['tier'] == a.tier]
DRUGS = sorted(p['pert_id'] for p in P); SIG = {p['pert_id']: p['sig_id'] for p in P}; CONC = {p['pert_id']: p['concentration'] for p in P}
TIER = {p['pert_id']: p['tier'] for p in P}; T = {d: TR[SIG[d]] for d in DRUGS}; n = len(DRUGS)
sig = pd.read_csv(R / 'two_arm/inputs/progression_signature.csv'); sigv = np.full(len(GENES), np.nan)
for g, d in zip(sig.gene.astype(str).str.upper(), sig.direction):
    if g in GIDX: sigv[GIDX[g]] = float(d)
SM = np.isfinite(sigv)
def rev(v): return float(-spearmanr(v[SM], sigv[SM]).statistic)
files = [B6 / 'completions_bicr6_rdkit.jsonl'] + ([Path(a.secondary_file)] if Path(a.secondary_file).exists() else [])
recs = []
for f in files: recs += [json.loads(l) for l in f.read_text(encoding='utf-8').splitlines() if l.strip()]
by = {}
for d in DRUGS:
    rr = {}
    for r in recs:
        if r['baseline'] == 'BICR6_l1000_level3' and r['pert_id'] == d and r['concentration'] == CONC[d] and r['draw'] not in rr: rr[r['draw']] = r
    by[d] = rr
nmax = 0
while nmax < a.maxdraw and all(nmax in by[d] for d in DRUGS): nmax += 1
assert nmax > 0, 'no complete draws for all compounds'
CONFIRMATORY_DRAWS = nmax >= a.minconf
use = {d: [by[d][k] for k in range(nmax)] for d in DRUGS}
RES = {d: np.stack([reconstruct([r['content']], ctrl)[0] for r in use[d]]) for d in DRUGS}
qc = pd.DataFrame([dict(drug=d, tier=TIER[d], n=len(use[d]), eos=sum(r['stop_type'] == 'eos' for r in use[d]),
     median_tokens=float(np.median([r['tokens_predicted'] for r in use[d]])),
     median_signed_genes=float(np.median([sum(len(x) for x in parse_genes(r['content'])) for r in use[d]]))) for d in DRUGS])
qc.to_csv(OUT / 'generation_qc.csv', index=False)
res = {d: RES[d].mean(0) for d in DRUGS}; pred = {d: MDG + res[d] for d in DRUGS}
rv_P = np.array([rev(pred[d]) for d in DRUGS]); rv_S = np.array([rev(res[d]) for d in DRUGS])
rv_T = np.array([rev(T[d]) for d in DRUGS]); rv_TmM = np.array([rev(T[d] - MDG) for d in DRUGS])
M1 = np.array([np.linalg.norm(res[d]) for d in DRUGS]); M2 = np.array([pred[d].std() for d in DRUGS]); TSD = np.array([T[d].std() for d in DRUGS])
rho = lambda x, y: float(spearmanr(x, y).statistic)
def perm_null(x, y, seed=SEED, k=NPERM):
    rng = np.random.default_rng(seed); rx = rankdata(x); ry = rankdata(y); rx = (rx - rx.mean()) / rx.std(); ry = (ry - ry.mean()) / ry.std()
    return np.array([float(np.mean(rx * ry[rng.permutation(len(y))])) for _ in range(k)])
def test(x, y):
    obs = rho(x, y); nl = perm_null(x, y); p95 = float(np.quantile(nl, 0.95))
    return dict(rho=obs, null_p95=p95, perm_p=float((1 + (nl >= obs).sum()) / (len(nl) + 1)), passes_null=bool(obs > 0 and obs > p95))
def fisher_ci(r, m):
    se = np.sqrt((1 + r * r / 2) / (m - 3)); zz = np.arctanh(r); return [float(np.tanh(zz - 1.96 * se)), float(np.tanh(zz + 1.96 * se))]
# drug-level bootstrap (paired: same resample for all statistics)
rng = np.random.default_rng(BSEED); bs = {k: [] for k in ('P', 'S', 'S2', 'M1', 'M2', 'P_minus_M1', 'P_minus_M2', 'S_minus_M1')}
for _ in range(NBOOT):
    i = rng.integers(0, n, n)
    vals = dict(P=rho(rv_P[i], rv_T[i]), S=rho(rv_S[i], rv_T[i]), S2=rho(rv_S[i], rv_TmM[i]), M1=rho(M1[i], rv_T[i]), M2=rho(M2[i], rv_T[i]))
    for k, v in vals.items(): bs[k].append(v)
    bs['P_minus_M1'].append(vals['P'] - vals['M1']); bs['P_minus_M2'].append(vals['P'] - vals['M2']); bs['S_minus_M1'].append(vals['S'] - vals['M1'])
ci = {k: [float(np.nanpercentile(v, 2.5)), float(np.nanpercentile(v, 97.5))] for k, v in bs.items()}
primary = test(rv_P, rv_T); secondary = test(rv_S, rv_T); tertiary = test(rv_S, rv_TmM)
m1 = test(M1, rv_T); m2 = test(M2, rv_T); m3 = dict(rho=rho(TSD, rv_T))
for dct, k in ((primary, 'P'), (secondary, 'S'), (tertiary, 'S2'), (m1, 'M1'), (m2, 'M2')):
    dct['drug_bootstrap_95ci'] = ci[k]; dct['fisher_95ci'] = fisher_ci(dct['rho'], n)
# oracle: cross-dose (alternate dose nearest on log scale; tie -> higher dose)
S6 = pd.read_csv(B6 / 'bicr6_signatures.tsv', sep='\t', dtype=str); S6 = S6[S6.qc_pass == '1'].copy(); S6['dose'] = S6.pert_dose.astype(float)
orc = []
for d in DRUGS:
    s = S6[S6.cmap_name == d]; d0 = float(s[s.sig_id == SIG[d]].dose.iloc[0]); oth = s[s.sig_id != SIG[d]]
    if len(oth) == 0: continue
    oth = oth.assign(dist=np.abs(np.log(oth.dose) - np.log(d0))).sort_values(['dist', 'dose'], ascending=[True, False])
    orc.append(dict(drug=d, scored_dose=d0, alt_dose=float(oth.dose.iloc[0]), rev_scored=rev(T[d]), rev_alt=rev(TR[oth.sig_id.iloc[0]]),
                    rev_mean_other=rev(np.mean([TR[x] for x in oth.sig_id], 0)), pearson_scored_vs_alt=float(pearsonr(T[d], TR[oth.sig_id.iloc[0]])[0])))
orc = pd.DataFrame(orc); orc.to_csv(OUT / 'oracle_cross_dose.csv', index=False)
oracle = test(orc.rev_alt.values, orc.rev_scored.values); oracle['n'] = len(orc)
rng = np.random.default_rng(BSEED); ob = []
for _ in range(NBOOT):
    i = rng.integers(0, len(orc), len(orc)); ob.append(rho(orc.rev_alt.values[i], orc.rev_scored.values[i]))
oracle['drug_bootstrap_95ci'] = [float(np.nanpercentile(ob, 2.5)), float(np.nanpercentile(ob, 97.5))]
oracle_mean = test(orc.rev_mean_other.values, orc.rev_scored.values)
dm = z['dmso']; loo = np.stack([dm[i] - np.delete(dm, i, 0).mean(0) for i in range(len(dm))])
rng = np.random.default_rng(BSEED); sim = []
for _ in range(200):
    A = [rev(T[d] + loo[rng.integers(len(loo))]) for d in DRUGS]; Bv = [rev(T[d] + loo[rng.integers(len(loo))]) for d in DRUGS]; sim.append(rho(A, Bv))
sim_p95 = primary['null_p95']
oracle_sim = dict(median=float(np.median(sim)), p05=float(np.quantile(sim, 0.05)), P_pass=float(np.mean(np.array(sim) > sim_p95)))
# CellGemma restricted to the oracle's 112 compounds (like-for-like with the oracle)
idx112 = [DRUGS.index(d) for d in orc.drug]; cg_on_oracle_set = rho(rv_P[idx112], rv_T[idx112])
# verdict
oracle_valid = bool(oracle['passes_null'])
beats_mag = bool(primary['rho'] > m1['rho'] and primary['rho'] > m2['rho'])
c1 = bool(primary['passes_null'] and beats_mag and oracle_valid and primary['drug_bootstrap_95ci'][0] > 0)
if not CONFIRMATORY_DRAWS: verdict = f'INCOMPLETE (only {nmax} complete draws < {a.minconf}); descriptive only'
elif not oracle_valid: verdict = 'DESCRIPTIVE ONLY (oracle fails its own bar; validity precondition A9.7 not met)'
else: verdict = 'C1-FP PASS' if c1 else 'C1-FP FAIL'
# descriptive: B1-style Pearson at n, subsets, subsample curve, draws-only bootstrap
pc = np.array([pearsonr(pred[d], T[d])[0] for d in DRUGS]); pm = np.array([pearsonr(MDG, T[d])[0] for d in DRUGS])
Mx = np.array([[pearsonr(pred[x], T[y])[0] for y in DRUGS] for x in DRUGS])
rng = np.random.default_rng(SEED); null_med = np.array([np.median(Mx[np.arange(n), rng.permutation(n)]) for _ in range(NPERM)])
own_rank = np.array([int((Mx[i] > Mx[i, i]).sum() + 1) for i in range(n)])
subsets = {}
for name, keep in (('A7_primary_10', [i for i, d in enumerate(DRUGS) if TIER[d] == 'primary']), ('fresh_109', [i for i, d in enumerate(DRUGS) if TIER[d] != 'primary'])):
    if len(keep) >= 5:
        subsets[name] = dict(n=len(keep), primary=rho(rv_P[keep], rv_T[keep]), secondary=rho(rv_S[keep], rv_T[keep]), M1=rho(M1[keep], rv_T[keep]),
                             primary_null_p95=float(np.quantile(perm_null(rv_P[keep], rv_T[keep]), 0.95)))
rng = np.random.default_rng(BSEED); curve = []
for m in (10, 20, 50, 80, n):
    if m > n: continue
    v = [rho(rv_P[i], rv_T[i]) for i in (rng.choice(n, m, replace=False) for _ in range(200))]
    curve.append(dict(n=m, median=float(np.median(v)), p05=float(np.quantile(v, .05)), p95=float(np.quantile(v, .95))))
rng = np.random.default_rng(BSEED); dboot = []
for _ in range(300):
    dboot.append(rho([rev(MDG + RES[d][rng.integers(0, nmax, nmax)].mean(0)) for d in DRUGS], rv_T))
df = pd.DataFrame(dict(drug=DRUGS, tier=[TIER[d] for d in DRUGS], concentration=[CONC[d] for d in DRUGS], sig_id=[SIG[d] for d in DRUGS],
     rev_pred_primary=rv_P, rev_pred_residual=rv_S, rev_truth=rv_T, rev_truth_minus_MDG=rv_TmM, mag_resid_l2=M1, mag_pred_sd=M2, truth_sd=TSD,
     pearson_CellGemma=pc, pearson_MDG=pm, own_truth_rank=own_rank))
df.to_csv(OUT / 'per_compound.csv', index=False)
summary = dict(amendment='9 (C1-FP)', n_compounds=n, n_draws_used=nmax, confirmatory_draw_count=CONFIRMATORY_DRAWS,
    eos_rate=float(qc.eos.sum() / qc.n.sum()), median_tokens=float(qc.median_tokens.median()),
    PRIMARY_MDG_plus_residual=primary, SECONDARY_residual_only=secondary, TERTIARY_residual_vs_truth_minus_MDG=tertiary,
    magnitude_M1_resid_l2=m1, magnitude_M2_pred_sd=m2, magnitude_M3_truth_sd_vs_truth_rev=m3,
    paired_diff_ci=dict(P_minus_M1=ci['P_minus_M1'], P_minus_M2=ci['P_minus_M2'], S_minus_M1=ci['S_minus_M1']),
    oracle_cross_dose=oracle, oracle_mean_other_doses=oracle_mean, oracle_dmso_sim=oracle_sim, cellgemma_primary_on_oracle_112=cg_on_oracle_set,
    oracle_valid=oracle_valid, beats_magnitude=beats_mag, VERDICT=verdict,
    descriptive=dict(median_pearson_CellGemma=float(np.median(pc)), median_pearson_MDG=float(np.median(pm)), pearson_null_median_p95=float(np.quantile(null_med, .95)),
        cg_beats_mdg_n=int((pc > pm).sum()), exact_top1=int((own_rank == 1).sum()), subsets=subsets, subsample_curve=curve,
        draws_only_bootstrap_95ci_FOOTNOTE=[float(np.percentile(dboot, 2.5)), float(np.percentile(dboot, 97.5))]),
    signature_genes_in_l1000_space=int(SM.sum()), files={str(f): hashlib.sha256(f.read_bytes()).hexdigest() for f in files},
    prompts_sha256=hashlib.sha256((B6 / 'prompts_bicr6_rdkit.jsonl').read_bytes()).hexdigest())
(OUT / 'summary.json').write_text(json.dumps(summary, indent=2, default=str)); print(json.dumps(summary, indent=2, default=str))
