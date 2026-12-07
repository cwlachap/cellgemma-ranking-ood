#!/usr/bin/env python3
"""Amendment 7a/7b SECONDARY scoring, v2. Identical to score_bicr6_secondary.py except:
 (a) fixes a TypeError (duplicate median_pearson_dedup_clamp kwarg) that stopped the original before writing its summary;
 (b) additionally reports the +GENE-decodes-negative fraction computed with the AS-IS parse (no dedup), i.e. exactly the
     definition decoder_fix/score_four_ways.py used for tahoe in testA_inversion.json, so the two are comparable.
New file; nothing overwritten. Usage: score_bicr6_secondary_v2.py <completions.jsonl> <outdir>"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr, pearsonr
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
import decoder_l1000_np as A; import decoder_l1000_np_dedup_clamp as B
COMP = Path(sys.argv[1]); OUT = Path(sys.argv[2]); OUT.mkdir(exist_ok=True)
z = np.load(HERE / 'bicr6_truth_l1000_level3.npz'); ctrl = z['ctrl']; TR = dict(zip(z['sig_ids'], z['truth'])); MDG = A.MDG
P = [p for p in map(json.loads, open(HERE / 'prompts_bicr6_rdkit.jsonl')) if p['tier'] == 'primary']
DR = sorted(p['pert_id'] for p in P); SIG = {p['pert_id']: p['sig_id'] for p in P}; CONC = {p['pert_id']: p['concentration'] for p in P}
recs = [json.loads(l) for l in COMP.read_text().splitlines() if l.strip()]
by = {d: sorted([r for r in recs if r['pert_id'] == d and r['concentration'] == CONC[d]], key=lambda r: r['draw']) for d in DR}
nmax = 0
while nmax < 32 and all(any(r['draw'] == nmax for r in by[d]) for d in DR): nmax += 1
rows = []; nup = nupneg = ndn = ndnpos = 0; PREDA = {}; PREDB = {}
aup = aupneg = adn = adnpos = 0   # as-is parse counters (testA definition)
baseline = np.maximum(0.0, ctrl + MDG)
for d in DR:
    use = [r for r in by[d] if r['draw'] < nmax]; T = TR[SIG[d]]
    ra = np.mean([A.reconstruct([r['content']], ctrl)[0] for r in use], 0); pa = MDG + ra
    rb = []
    for r in use:
        res, _, _, raw = B.reconstruct([r['content']], ctrl, return_raw=True); rb.append(res)
        for s, v in raw: nup += (s == 1).sum(); nupneg += ((s == 1) & (v < 0)).sum(); ndn += (s == 0).sum(); ndnpos += ((s == 0) & (v > 0)).sum()
        up, down = A.parse_genes(r['content']); feats, cv, signs = [], [], []
        for is_up, gl in ((1.0, up), (0.0, down)):
            for rank, g in enumerate(gl):
                feats.append([is_up, float(rank), float(len(up)), float(len(down))] + [0.0] * 7 + [1.0]); cv.append(baseline[A.GIDX[g]]); signs.append(is_up)
        if feats:
            vals = A.decoder_forward(np.array(feats), np.array(cv)); signs = np.array(signs)
            aupneg += int(((signs == 1.0) & (vals < 0)).sum()); aup += int((signs == 1.0).sum())
            adnpos += int(((signs == 0.0) & (vals > 0)).sum()); adn += int((signs == 0.0).sum())
    pb = MDG + np.mean(rb, 0); PREDA[d] = pa; PREDB[d] = pb
    top = np.argsort(-np.abs(T))[:200]
    rows.append(dict(drug=d, n_draws=len(use), eos=sum(r['stop_type'] == 'eos' for r in use),
        pearson_frozen=pearsonr(pa, T)[0], pearson_dedup_clamp=pearsonr(pb, T)[0], pearson_MDG=pearsonr(MDG, T)[0],
        spearman_all_frozen=spearmanr(pa, T).statistic, spearman_all_MDG=spearmanr(MDG, T).statistic, spearman_all_dedup_clamp=spearmanr(pb, T).statistic,
        spearman_top200_frozen=spearmanr(pa[top], T[top]).statistic, spearman_top200_MDG=spearmanr(MDG[top], T[top]).statistic,
        spearman_top200_dedup_clamp=spearmanr(pb[top], T[top]).statistic))
df = pd.DataFrame(rows); df.to_csv(OUT / 'secondary_per_drug.csv', index=False)
n = len(DR); rng = np.random.default_rng(20261204)
Mb = np.array([[pearsonr(PREDB[a], TR[SIG[b]])[0] for b in DR] for a in DR])
null_b = np.array([np.median(Mb[np.arange(n), rng.permutation(n)]) for _ in range(20000)])
summ = dict(n_draws=nmax,
    plus_gene_decode_negative_frac_dedup=float(nupneg / max(nup, 1)), plus_n_dedup=int(nup),
    minus_gene_decode_positive_frac_dedup=float(ndnpos / max(ndn, 1)), minus_n_dedup=int(ndn),
    plus_gene_decode_negative_frac_asis=float(aupneg / max(aup, 1)), plus_gene_n_asis=int(aup),
    minus_gene_decode_positive_frac_asis=float(adnpos / max(adn, 1)), minus_gene_n_asis=int(adn),
    dedup_clamp_null_p95=float(np.quantile(null_b, .95)),
    dedup_clamp_beats_mdg_n=int((df.pearson_dedup_clamp > df.pearson_MDG).sum()),
    dedup_clamp_exact_top1=int(sum(np.argmax(Mb[i]) == i for i in range(n))),
    **{f'median_{c}': float(df[c].median()) for c in df.columns if c.startswith(('spearman', 'pearson'))})
(OUT / 'secondary_summary.json').write_text(json.dumps(summ, indent=2)); print(json.dumps(summ, indent=2)); print(df.round(3).to_string())
