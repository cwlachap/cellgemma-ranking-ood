#!/usr/bin/env python3
# NOTE (v0.11): this file is truncated in the archive (ends mid-line at line 29) and does not run. No manuscript number depends on it:
# PRIMARY on the oracle compound set comes from score_fullplate.py (summary.json key cellgemma_primary_on_oracle_112, computed on n = 113).
"""Post-scoring reconciliation (A9 text vs frozen scorer). Does NOT change the scorer or its outputs.
1) A9.7 names 7 single-dose compounds incl. bortezomib; the frozen scorer kept bortezomib (it has other QC-passing
   wells at the SAME 20.1 uM dose), giving oracle n=113. Recompute the cross-dose oracle at the protocol's n=112
   with the identical null (seed 20261204, 20k perms) and bootstrap (seed 20261205, 10k).
2) CellGemma primary on the same 112.
3) Descriptive: primary with trifluoperazine's one token-cap draw (draw 4) excluded (15-draw mean for that compound)."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr, rankdata
HERE = Path(__file__).resolve().parent; FP = HERE.parent; B6 = FP.parent; sys.path.insert(0, str(B6))
from decoder_l1000_np import reconstruct, GENES, GIDX, MDG
R = B6.parent;  # repo root (was hard-coded)
RES = FP / 'results_fullplate_119x16'
SEED = 20261204; BSEED = 20261205
rho = lambda x, y: float(spearmanr(x, y).statistic)
def perm_null(x, y, seed=SEED, k=20000):
    rng = np.random.default_rng(seed); rx = rankdata(x); ry = rankdata(y); rx = (rx - rx.mean()) / rx.std(); ry = (ry - ry.mean()) / ry.std()
    return np.array([float(np.mean(rx * ry[rng.permutation(len(y))])) for _ in range(k)])
def test(x, y):
    obs = rho(x, y); nl = perm_null(x, y); p95 = float(np.quantile(nl, 0.95))
    return dict(rho=obs, null_p95=p95, perm_p=float((1 + (nl >= obs).sum()) / (len(nl) + 1)), passes_null=bool(obs > 0 and obs > p95), n=len(x))
def boot(x, y):
    rng = np.random.default_rng(BSEED); n = len(x); v = []
    for _ in range(10000):
        i = rng.integers(0, n, n); v.append(rho(x[i], y[i]))
    return [float(np.nanpercentile(v, 2.5)), float(np.nanpercentile(v, 97.5))]
o = pd.read_csv(RES / 'oracle_cross_dose.csv'); o112 = o[o.drug != 'bortezomib'].reset_index(drop=True
