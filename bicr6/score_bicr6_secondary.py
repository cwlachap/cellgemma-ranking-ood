"""Amendment 7a descriptive/secondary outputs: dedup+clamp variant, per-drug Spearman rank agreement (all genes, top-200 |truth|),
sign-inversion fraction under the l1000 decoder. Usage: score_bicr6_secondary.py <completions.jsonl> <outdir>"""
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
for d in DR:
    use = [r for r in by[d] if r['draw'] < nmax]; T = TR[SIG[d]]
    ra = np.mean([A.reconstruct([r['content']], ctrl)[0] for r in use], 0); pa = MDG + ra
    rb = []; 
    for r in use:
        res, _, _, raw = B.reconstruct([r['content']], ctrl, return_raw=True); rb.append(res)
        for s, v in raw: nup += (s == 1).sum(); nupneg += ((s == 1) & (v < 0)).sum(); ndn += (s == 0).sum(); ndnpos += ((s == 0) & (v > 0)).sum()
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
summ = dict(n_draws=nmax, plus_gene_decode_negative_frac=float(nupneg / max(nup, 1)), plus_n=int(nup),
    minus_gene_decode_positive_frac=float(ndnpos / max(ndn, 1)), minus_n=int(ndn),
    median_pearson_dedup_clamp=float(df.pearson_dedup_clamp.median()), dedup_clamp_null_p95=float(np.quantile(null_b, .95)),
    dedup_clamp_beats_mdg_n=int((df.pearson_dedup_clamp > df.pearson_MDG).sum()), dedup_clamp_exact_top1=int(sum(np.argmax(Mb[i]) == i for i in range(n))),
    **{f'median_{c}': float(df[c].median()) for c in df.columns if c.startswith(('spearman', 'pearson'))})
(OUT / 'secondary_summary.json').write_text(json.dumps(summ, indent=2)); print(json.dumps(summ, indent=2)); print(df.round(3).to_string())
