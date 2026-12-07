#!/usr/bin/env python3
"""A3 sensitivity: re-score C1-FP with vectors restricted to L1000 landmark genes.
No new GPU. Landmark list from bicr6/geneinfo_beta.txt (feature_space==landmark, n=978).
Uses the same frozen scorer logic as score_fullplate.py; only the gene mask for rev()/Pearson/M1/M2 changes.
"""
import json, sys, argparse
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr, pearsonr, rankdata
HERE = Path(__file__).resolve().parent; B6 = HERE.parent; sys.path.insert(0, str(B6))
from decoder_l1000_np import reconstruct, GENES, GIDX, MDG, parse_genes
R = Path(__file__).resolve().parents[2]  # repo root
OUT = HERE / 'landmark978'; OUT.mkdir(parents=True, exist_ok=True)
SEED = 20261204; BSEED = 20261205; NPERM = 20000; NBOOT = 10000

# --- landmark mask ---
gi = pd.read_csv(B6 / 'geneinfo_beta.txt', sep='\t')
lm_all = [str(s).upper() for s in gi.loc[gi.feature_space == 'landmark', 'gene_symbol']]
assert len(lm_all) == 978
lm_in = [g for g in lm_all if g in GIDX]
lm_miss = [g for g in lm_all if g not in GIDX]
LM = np.zeros(len(GENES), dtype=bool)
for g in lm_in: LM[GIDX[g]] = True
assert LM.sum() == len(lm_in)

z = np.load(B6 / 'bicr6_truth_l1000_level3.npz'); assert list(z['genes']) == GENES
ctrl = z['ctrl']; TR = dict(zip(z['sig_ids'], z['truth']))
P = [json.loads(l) for l in open(B6 / 'prompts_bicr6_rdkit.jsonl')]
DRUGS = sorted(p['pert_id'] for p in P); SIG = {p['pert_id']: p['sig_id'] for p in P}; CONC = {p['pert_id']: p['concentration'] for p in P}
TIER = {p['pert_id']: p['tier'] for p in P}; T = {d: TR[SIG[d]] for d in DRUGS}; n = len(DRUGS)

sig = pd.read_csv(R / 'two_arm/inputs/progression_signature.csv')
sigv = np.full(len(GENES), np.nan)
for g, d in zip(sig.gene.astype(str).str.upper(), sig.direction):
    if g in GIDX: sigv[GIDX[g]] = float(d)
# FULL-space mask (original) and LANDMARK-only mask
SM_full = np.isfinite(sigv)
SM = SM_full & LM  # signature ∩ landmarks ∩ GENES
n_sig_full = int(SM_full.sum()); n_sig_lm = int(SM.sum())
n_up = int(((sigv > 0) & SM).sum()); n_down = int(((sigv < 0) & SM).sum())

def rev(v):
    return float(-spearmanr(v[SM], sigv[SM]).statistic)

files = [B6 / 'completions_bicr6_rdkit.jsonl', B6 / 'completions_bicr6_fullplate.jsonl']
recs = []
for f in files:
    if f.exists():
        recs += [json.loads(l) for l in f.read_text(encoding='utf-8').splitlines() if l.strip()]
by = {}
for d in DRUGS:
    rr = {}
    for r in recs:
        if r['baseline'] == 'BICR6_l1000_level3' and r['pert_id'] == d and r['concentration'] == CONC[d] and r['draw'] not in rr:
            rr[r['draw']] = r
    by[d] = rr
nmax = 0
while nmax < 16 and all(nmax in by[d] for d in DRUGS):
    nmax += 1
assert nmax == 16, f'expected 16 draws, got {nmax}'
use = {d: [by[d][k] for k in range(nmax)] for d in DRUGS}
print(f'reconstructing {n}×{nmax} = {n*nmax} draws …', flush=True)
RES = {d: np.stack([reconstruct([r['content']], ctrl)[0] for r in use[d]]) for d in DRUGS}
print('done reconstruct', flush=True)

res = {d: RES[d].mean(0) for d in DRUGS}
# landmark-restricted vectors
pred = {d: (MDG + res[d]) for d in DRUGS}
rv_P = np.array([rev(pred[d]) for d in DRUGS])
rv_S = np.array([rev(res[d]) for d in DRUGS])
rv_T = np.array([rev(T[d]) for d in DRUGS])
rv_TmM = np.array([rev(T[d] - MDG) for d in DRUGS])
# M1/M2 over landmark genes only
M1 = np.array([np.linalg.norm(res[d][LM]) for d in DRUGS])
M2 = np.array([pred[d][LM].std() for d in DRUGS])
TSD = np.array([T[d][LM].std() for d in DRUGS])

rho = lambda x, y: float(spearmanr(x, y).statistic)
def perm_null(x, y, seed=SEED, k=NPERM):
    rng = np.random.default_rng(seed); rx = rankdata(x); ry = rankdata(y)
    rx = (rx - rx.mean()) / rx.std(); ry = (ry - ry.mean()) / ry.std()
    return np.array([float(np.mean(rx * ry[rng.permutation(len(y))])) for _ in range(k)])
def test(x, y):
    obs = rho(x, y); nl = perm_null(x, y); p95 = float(np.quantile(nl, 0.95))
    return dict(rho=obs, null_p95=p95, perm_p=float((1 + (nl >= obs).sum()) / (len(nl) + 1)),
                passes_null=bool(obs > 0 and obs > p95))
def fisher_ci(r, m):
    se = np.sqrt((1 + r * r / 2) / (m - 3)); zz = np.arctanh(r)
    return [float(np.tanh(zz - 1.96 * se)), float(np.tanh(zz + 1.96 * se))]

rng = np.random.default_rng(BSEED)
bs = {k: [] for k in ('P', 'S', 'S2', 'M1', 'M2', 'P_minus_M1', 'P_minus_M2', 'S_minus_M1')}
for _ in range(NBOOT):
    i = rng.integers(0, n, n)
    vals = dict(P=rho(rv_P[i], rv_T[i]), S=rho(rv_S[i], rv_T[i]), S2=rho(rv_S[i], rv_TmM[i]),
                M1=rho(M1[i], rv_T[i]), M2=rho(M2[i], rv_T[i]))
    for k, v in vals.items(): bs[k].append(v)
    bs['P_minus_M1'].append(vals['P'] - vals['M1']); bs['P_minus_M2'].append(vals['P'] - vals['M2'])
    bs['S_minus_M1'].append(vals['S'] - vals['M1'])
ci = {k: [float(np.nanpercentile(v, 2.5)), float(np.nanpercentile(v, 97.5))] for k, v in bs.items()}
primary = test(rv_P, rv_T); secondary = test(rv_S, rv_T); tertiary = test(rv_S, rv_TmM)
m1 = test(M1, rv_T); m2 = test(M2, rv_T)
for dct, k in ((primary, 'P'), (secondary, 'S'), (tertiary, 'S2'), (m1, 'M1'), (m2, 'M2')):
    dct['drug_bootstrap_95ci'] = ci[k]; dct['fisher_95ci'] = fisher_ci(dct['rho'], n)

# oracle
S6 = pd.read_csv(B6 / 'bicr6_signatures.tsv', sep='\t', dtype=str); S6 = S6[S6.qc_pass == '1'].copy(); S6['dose'] = S6.pert_dose.astype(float)
orc = []
for d in DRUGS:
    s = S6[S6.cmap_name == d]; d0 = float(s[s.sig_id == SIG[d]].dose.iloc[0]); oth = s[s.sig_id != SIG[d]]
    if len(oth) == 0: continue
    oth = oth.assign(dist=np.abs(np.log(oth.dose) - np.log(d0))).sort_values(['dist', 'dose'], ascending=[True, False])
    orc.append(dict(drug=d, scored_dose=d0, alt_dose=float(oth.dose.iloc[0]), rev_scored=rev(T[d]),
                    rev_alt=rev(TR[oth.sig_id.iloc[0]]),
                    pearson_scored_vs_alt=float(pearsonr(T[d][LM], TR[oth.sig_id.iloc[0]][LM])[0])))
orc = pd.DataFrame(orc); orc.to_csv(OUT / 'oracle_cross_dose.csv', index=False)
oracle = test(orc.rev_alt.values, orc.rev_scored.values); oracle['n'] = len(orc)
rng = np.random.default_rng(BSEED); ob = []
for _ in range(NBOOT):
    i = rng.integers(0, len(orc), len(orc)); ob.append(rho(orc.rev_alt.values[i], orc.rev_scored.values[i]))
oracle['drug_bootstrap_95ci'] = [float(np.nanpercentile(ob, 2.5)), float(np.nanpercentile(ob, 97.5))]

oracle_valid = bool(oracle['passes_null'])
beats_mag = bool(primary['rho'] > m1['rho'] and primary['rho'] > m2['rho'])
c1 = bool(primary['passes_null'] and beats_mag and oracle_valid and primary['drug_bootstrap_95ci'][0] > 0)
verdict = 'C1-FP PASS' if c1 else 'C1-FP FAIL'

# descriptive Pearson on landmarks
pc = np.array([pearsonr(pred[d][LM], T[d][LM])[0] for d in DRUGS])
pm = np.array([pearsonr(MDG[LM], T[d][LM])[0] for d in DRUGS])

df = pd.DataFrame(dict(drug=DRUGS, tier=[TIER[d] for d in DRUGS],
     rev_pred_primary=rv_P, rev_pred_residual=rv_S, rev_truth=rv_T,
     mag_resid_l2=M1, mag_pred_sd=M2, pearson_CellGemma=pc, pearson_MDG=pm))
df.to_csv(OUT / 'per_compound.csv', index=False)

meta = dict(
    analysis='A3 landmark-978 sensitivity',
    landmark_source='bicr6/geneinfo_beta.txt feature_space==landmark (LINCS 2020 beta geneinfo)',
    n_landmarks_listed=978,
    n_landmarks_in_GENES=int(LM.sum()),
    landmarks_missing_from_GENES=lm_miss,
    n_signature_genes_in_full_GENES=n_sig_full,
    n_signature_genes_in_landmarks=n_sig_lm,
    n_signature_up_in_landmarks=n_up,
    n_signature_down_in_landmarks=n_down,
    n_compounds=n, n_draws_used=nmax,
    PRIMARY_MDG_plus_residual=primary,
    SECONDARY_residual_only=secondary,
    TERTIARY_residual_vs_truth_minus_MDG=tertiary,
    magnitude_M1_resid_l2=m1, magnitude_M2_pred_sd=m2,
    paired_diff_ci=dict(P_minus_M1=ci['P_minus_M1'], P_minus_M2=ci['P_minus_M2'], S_minus_M1=ci['S_minus_M1']),
    oracle_cross_dose=oracle, oracle_valid=oracle_valid, beats_magnitude=beats_mag, VERDICT=verdict,
    descriptive=dict(median_pearson_CellGemma=float(np.median(pc)), median_pearson_MDG=float(np.median(pm)),
                     cg_beats_mdg=int((pc > pm).sum())),
    comparison_to_full_space=dict(
        full_PRIMARY_rho=0.20764824961420045, full_SECONDARY_rho=0.3063101878479927,
        full_n_signature_genes=521, note='full-space numbers from results_fullplate_119x16/summary.json'),
)
json.dump(meta, open(OUT / 'summary.json', 'w'), indent=2)
# also paper/data copy
(Path(R) / 'paper/data').mkdir(parents=True, exist_ok=True)
json.dump(meta, open(R / 'paper/data/landmark978_sensitivity.json', 'w'), indent=2)

# markdown report
md = f"""# A3 Landmark-978 sensitivity (BICR6 C1-FP)

**Date:** 2026-12-06 (America/New_York). No new GPU generations — re-score of existing 119×16 completions.

## Landmark list
- **Source:** `bicr6/geneinfo_beta.txt`, rows with `feature_space == landmark` (LINCS 2020 beta release geneinfo shipped with this project).
- **Listed:** 978 landmarks.
- **Present in CellGemma L1000 decoder gene list (`GENES`, n={len(GENES)}):** {LM.sum()}.
- **Missing from GENES ({len(lm_miss)}):** {', '.join(lm_miss)}.

## Signature intersection
- Full Level-3/GENES space: **{n_sig_full}** of 892 GSE26549 signature genes (as in main paper).
- Landmark ∩ GENES: **{n_sig_lm}** signature genes ({n_up} up, {n_down} down).
- The reversal axis is therefore much thinner than the main analysis (521 → {n_sig_lm}). Numbers below are reported anyway; interpret with that caveat.

## C1-FP results (landmark-masked)

| Statistic | Landmark-978 | Full space (paper) |
|---|---|---|
| PRIMARY ρ | **{primary['rho']:.4f}** | 0.2076 |
| PRIMARY null p95 | {primary['null_p95']:.4f} | 0.1498 |
| PRIMARY perm p | {primary['perm_p']:.4f} | 0.0112 |
| PRIMARY drug CI | [{primary['drug_bootstrap_95ci'][0]:.4f}, {primary['drug_bootstrap_95ci'][1]:.4f}] | [0.022, 0.386] |
| SECONDARY ρ | **{secondary['rho']:.4f}** | 0.3063 |
| M1 ρ | {m1['rho']:.4f} | 0.0506 |
| M2 ρ | {m2['rho']:.4f} | 0.1295 |
| P−M1 CI | {ci['P_minus_M1']} | [-0.039, 0.350] |
| P−M2 CI | {ci['P_minus_M2']} | [-0.134, 0.287] |
| Oracle ρ (n={oracle['n']}) | {oracle['rho']:.4f} | 0.3831 |
| Oracle null p95 | {oracle['null_p95']:.4f} | 0.1536 |
| Median Pearson Δ (CG / MDG) | {float(np.median(pc)):.4f} / {float(np.median(pm)):.4f} | 0.100 / 0.091 |
| CG > MDG | {(pc>pm).sum()}/119 | 85/119 |
| **VERDICT** | **{verdict}** | C1-FP PASS |

## Interpretation
- Signature gene count on landmarks is small ({n_sig_lm}); the axis is under-powered relative to the main analysis.
- PRIMARY landmark ρ = {primary['rho']:.4f} vs full-space 0.208: {'survives in the same direction and magnitude band' if primary['rho']>0.1 else 'attenuated' if primary['rho']>0 else 'lost / reversed'}.
- Pass rule on landmarks: null={primary['passes_null']}, beats_mag={beats_mag}, oracle_valid={oracle_valid}, CI_lo>0={primary['drug_bootstrap_95ci'][0]>0} → {verdict}.

Artifacts: `bicr6/fullplate/landmark978/`, `paper/data/landmark978_sensitivity.json`.
"""
(OUT / 'REPORT.md').write_text(md)
(R / 'paper/data/landmark978_sensitivity.md').write_text(md)
print(json.dumps({k: meta[k] for k in ('n_landmarks_in_GENES','n_signature_genes_in_landmarks','PRIMARY_MDG_plus_residual','SECONDARY_residual_only','VERDICT')}, indent=2))
