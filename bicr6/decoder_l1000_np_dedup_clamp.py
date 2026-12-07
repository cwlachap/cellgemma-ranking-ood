"""Amendment 7a SECONDARY: l1000 decoder with Amendment 8 first-mention dedup + directional sign clamp (same logic as
decoder_fix/decoder_np_v2.py, but l1000 weights/MDG from decoder_l1000_np)."""
import numpy as np
from decoder_l1000_np import GENES, GIDX, MDG, decoder_forward
def parse_genes_dedup(text):
    seen = set(); up = []; down = []
    for t in text.split():
        if t and t[0] in '+-':
            g = t[1:].upper()
            if g in GIDX and g not in seen:
                seen.add(g); (up if t[0] == '+' else down).append(g)
    return up, down
def reconstruct(texts, ctrl_expr, clamp=True, return_raw=False):
    baseline = np.maximum(0.0, ctrl_expr + MDG); res = []; raw = []
    for text in texts:
        up, down = parse_genes_dedup(text); rv = np.zeros_like(baseline); feats, cv, idxs, signs = [], [], [], []
        for is_up, gl in ((1.0, up), (0.0, down)):
            for rank, g in enumerate(gl):
                feats.append([is_up, float(rank), float(len(up)), float(len(down))] + [0.0] * 7 + [1.0]); cv.append(baseline[GIDX[g]]); idxs.append(GIDX[g]); signs.append(is_up)
        if feats:
            vals = decoder_forward(np.array(feats), np.array(cv)); signs = np.array(signs); raw.append((signs, vals.copy()))
            if clamp: vals = np.where(signs == 1.0, np.maximum(0.0, vals), np.minimum(0.0, vals))
            rv[idxs] = vals
        res.append(rv)
    r = np.mean(res, axis=0)
    return (r, MDG + r, baseline, raw) if return_raw else (r, MDG + r, baseline)
