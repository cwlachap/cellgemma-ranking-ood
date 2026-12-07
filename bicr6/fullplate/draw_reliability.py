"""Pre-registration input (prediction-only, no truth used): split-half reliability of the across-drug predicted
reversal ranking vs number of draws, on the existing 10-drug x 32-draw RDKit completions."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr
H = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(H))
from decoder_l1000_np import reconstruct, GENES, GIDX, MDG
R = Path(__file__).resolve().parents[2]  # repo root
z = np.load(H / 'bicr6_truth_l1000_level3.npz'); ctrl = z['ctrl']
sig = pd.read_csv(R / 'two_arm/inputs/progression_signature.csv'); sigv = np.full(len(GENES), np.nan)
for g, d in zip(sig.gene.astype(str).str.upper(), sig.direction):
    if g in GIDX: sigv[GIDX[g]] = float(d)
SM = np.isfinite(sigv)
rev = lambda v: float(-spearmanr(v[SM], sigv[SM]).statistic)
recs = [json.loads(l) for l in open(H / 'completions_bicr6_rdkit.jsonl')]
D = sorted({r['pert_id'] for r in recs})
RES = {d: np.stack([reconstruct([r['content']], ctrl)[0] for r in sorted([r for r in recs if r['pert_id'] == d], key=lambda r: r['draw'])]) for d in D}
rng = np.random.default_rng(20261205); out = []
for k in (2, 4, 8, 12, 16):
    a_p, a_r, a_m = [], [], []
    for _ in range(200):
        A, B = {}, {}
        for d in D:
            p = rng.permutation(32); A[d] = RES[d][p[:k]].mean(0); B[d] = RES[d][p[k:2 * k]].mean(0)
        a_p.append(spearmanr([rev(MDG + A[d]) for d in D], [rev(MDG + B[d]) for d in D]).statistic)
        a_r.append(spearmanr([rev(A[d]) for d in D], [rev(B[d]) for d in D]).statistic)
        a_m.append(spearmanr([np.linalg.norm(A[d]) for d in D], [np.linalg.norm(B[d]) for d in D]).statistic)
    out.append(dict(draws_per_half=k, primary_MDGplusRes_median=np.median(a_p), primary_p05=np.quantile(a_p, .05),
                    residual_only_median=np.median(a_r), residual_only_p05=np.quantile(a_r, .05), magnitude_median=np.median(a_m)))
df = pd.DataFrame(out).round(3); print(df.to_string(index=False)); df.to_csv('draw_reliability.csv', index=False)
