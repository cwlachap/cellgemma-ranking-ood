"""Numpy ExpressionDecoder for the l1000 decoder: same code as cellgemma_lit/decoder_np.py, weights read from
decoders_l1000/model.safetensors (HF google/cellgemma-e4b decoders/l1000). Optional dir argument for the self-check."""
import json, numpy as np
from pathlib import Path
from safetensors.numpy import load_file
def load(d=Path(__file__).resolve().parent / 'decoders_l1000'):
    W = {k: v.astype(np.float64) for k, v in load_file(str(Path(d) / 'model.safetensors')).items()}
    md = json.load(open(Path(d) / 'mean_delta_global.json'))
    G = [g.upper() for g in md]; return W, G, {g: i for i, g in enumerate(G)}, np.array(list(md.values()), float)
W, GENES, GIDX, MDG = load()
def parse_genes(text, gidx=None):
    gidx = gidx or GIDX; toks = text.split()
    up = [t[1:].upper() for t in toks if t.startswith('+')]; down = [t[1:].upper() for t in toks if t.startswith('-')]
    return [g for g in up if g in gidx], [g for g in down if g in gidx]
def decoder_forward(features, ctrl, W=W):
    x = np.concatenate([features, ctrl.reshape(-1, 1)], axis=1)
    x = (x - W['bn0.running_mean']) / np.sqrt(W['bn0.running_var'] + 1e-5) * W['bn0.weight'] + W['bn0.bias']
    for i in (1, 3, 5):
        x = np.maximum(0.0, x @ W[f'mlp.{i}.weight'].T + W[f'mlp.{i}.bias'])
    x = x @ W['mlp.7.weight'].T + W['mlp.7.bias']
    eps = 1e-6; c = ctrl.reshape(-1, 1)
    ctrl_safe = c - np.where(x >= 0, eps, -eps)
    neg_delta = ctrl_safe * (np.exp(np.minimum(x / ctrl_safe, 88.0)) - 1.0)
    return (np.where(x > 0, x, neg_delta) + eps).ravel()
def reconstruct(texts, ctrl_expr, W=W, GIDX_=None, MDG_=None):
    GIDX_ = GIDX_ or GIDX; MDG_ = MDG if MDG_ is None else MDG_
    baseline = np.maximum(0.0, ctrl_expr + MDG_); res = []
    for text in texts:
        up, down = parse_genes(text, GIDX_); rv = np.zeros_like(baseline); feats, cv, idxs = [], [], []
        for is_up, gl in ((1.0, up), (0.0, down)):
            for rank, g in enumerate(gl):
                feats.append([is_up, float(rank), float(len(up)), float(len(down))] + [0.0] * 7 + [1.0]); cv.append(baseline[GIDX_[g]]); idxs.append(GIDX_[g])
        if feats: rv[idxs] = decoder_forward(np.array(feats), np.array(cv), W)
        res.append(rv)
    r = np.mean(res, axis=0); return r, MDG_ + r, baseline
