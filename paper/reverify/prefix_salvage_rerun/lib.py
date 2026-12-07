"""Shared helpers for the prefix-salvage analysis (CPU only). Uses the Amendment-8 adopted decoder
(decoder_fix/decoder_np_v2.py: first-mention dedup + sign clamp) with frozen weights/MDG."""
import json, sys
import numpy as np
import os; R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))) + '/'  # repo root
sys.path.insert(0, R + 'decoder_fix'); sys.path.insert(0, R + 'cellgemma_lit')
from decoder_np_v2 import reconstruct as reconstruct_v2
from decoder_np import GENES, GIDX, MDG

NGRID = [25, 50, 100, 150, 200, 300, 400, 500, 650, 800, 1000, 1500, 2000, 3000, 4096]

def load_jsonl(p):
    return [json.loads(l) for l in open(p) if l.strip()]

def signed_words(text):
    """Signed gene words in emission order (raw; includes duplicates and out-of-vocab)."""
    return [t for t in text.split() if t and t[0] in '+-' and len(t) > 1]

def prefix_text(text, n):
    """First n signed gene words (emission positions). n counts signed words, not BPE tokens."""
    return ' '.join(signed_words(text)[:n])

def ctrl_vec(path):
    c = json.load(open(path)); return np.array([float(c.get(g, 0.0)) for g in GENES])

def first_mention(text, n=None):
    """Ordered unique genes with sign of first mention (in-vocab only), within the first n signed words."""
    seen = {}; 
    for t in signed_words(text)[:n]:
        g = t[1:].upper()
        if g in GIDX and g not in seen: seen[g] = 1 if t[0] == '+' else -1
    return seen

def de_metrics(fm, truth, top=100, prec_pool=1000):
    """fm: dict gene->sign (first mention). Signed recall of truth top-`top` |delta| genes and sign precision among
    emitted genes that are in truth top-`prec_pool` |delta|."""
    order = np.argsort(-np.abs(truth)); topi = order[:top]; pooli = set(order[:prec_pool].tolist())
    hit = sum(1 for i in topi if GENES[i] in fm and fm[GENES[i]] == np.sign(truth[i]))
    pr = [(fm[g] == np.sign(truth[GIDX[g]])) for g in fm if GIDX[g] in pooli]
    return hit / top, (np.mean(pr) if pr else np.nan), len(pr)

def score(texts, ctrl, truth):
    """Pearson delta (MDG+res vs truth) and residual Pearson (res vs truth-MDG) for pooled draws."""
    r, d, _ = reconstruct_v2(texts, ctrl)
    pd_ = np.corrcoef(d, truth)[0, 1]
    pr_ = np.corrcoef(r, truth - MDG)[0, 1] if np.any(r) else np.nan
    return pd_, pr_

def degeneracy_profile(text):
    """Per-position (signed word index) arrays: is_dup (gene seen before, sign ignored), cumulative dup rate."""
    seen = set(); dup = []
    for t in signed_words(text):
        g = t[1:].upper(); dup.append(g in seen); seen.add(g)
    dup = np.array(dup, bool)
    cum = np.cumsum(dup) / np.arange(1, len(dup) + 1) if len(dup) else dup
    return dup, cum

def onset(dup, win=50, thr=0.5):
    """First position p where novel-gene rate in window [p, p+win) falls below thr. None if never."""
    if len(dup) < win: return None
    nov = 1 - np.convolve(dup.astype(float), np.ones(win) / win, mode='valid')
    idx = np.where(nov < thr)[0]
    return int(idx[0]) if len(idx) else None
