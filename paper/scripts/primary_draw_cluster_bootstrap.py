#!/usr/bin/env python3
"""Post hoc crossed two-way bootstrap of the C1-FP PRIMARY Spearman (ρ = 0.208, 119 compounds).

The pre-registered drug-level bootstrap resamples compounds and treats their
PRIMARY scores as fixed. Compounds in one draw index can share a sampling seed,
so those scores are not independent. This sensitivity resamples the 119
compounds with replacement and, independently, the 16 scoring-draw indices,
applying that draw sample identically to every compound (16 clusters). A
compound's prediction in a replicate is rev(mean over the resampled draws of
MDG + that draw's residual). Truth reversals are the archived per-compound
values and move with the compound resample. 10,000 replicates, seed 20261205
(the drug-level bootstrap seed), percentile 95% interval. With only 16 clusters
the interval is wide and can be conservative or unstable. It does not overrule
the pre-registered verdict, and the label-permutation null is unaffected.

Per-draw signature-gene predictions are cached in
paper/data/primary_per_draw_sigpred.npz so a rerun does not need the decoder.
Rebuild that cache with --rebuild and CELLGEMMA_L1000_DECODER (or
bicr6/decoders_l1000) pointing at google/cellgemma-e4b decoders/l1000.
No GPU and no new generations.
"""
import json, os, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

ROOT = Path(__file__).resolve().parents[2]
PAPER = ROOT / 'paper'
NPZ = PAPER / 'data' / 'primary_per_draw_sigpred.npz'
OUT = PAPER / 'data' / 'primary_draw_cluster_bootstrap.json'
PC = ROOT / 'bicr6' / 'fullplate' / 'results_fullplate_119x16' / 'per_compound.csv'
NBOOT = 10000
SEED = 20261205
NDRAW = 16


def _spearman_rows(X, y):
    """Spearman of each row of X against y. X is (n, p), y is (p,)."""
    rx = rankdata(X, axis=1).astype(np.float64)
    ry = rankdata(y).astype(np.float64)
    rx -= rx.mean(axis=1, keepdims=True)
    ry -= ry.mean()
    rx /= rx.std(axis=1, keepdims=True)
    ry /= ry.std()
    return (rx * ry).mean(axis=1)


def _rev_matrix(pred_sig, sigv):
    """rev(v) = -spearman(v, signature direction), one value per row."""
    return -_spearman_rows(pred_sig, sigv)


def load_cache():
    z = np.load(NPZ, allow_pickle=True)
    return z['drugs'].astype(str), z['pred_sig'], z['sigv'], z['rev_truth']


def rebuild_cache():
    dec = Path(os.environ.get('CELLGEMMA_L1000_DECODER', ROOT / 'bicr6' / 'decoders_l1000'))
    sys.path.insert(0, str(ROOT / 'bicr6'))
    # decoder_l1000_np.load() reads a directory argument; importing the module
    # also calls load() on the default path, so load the functions after the
    # directory exists.
    if not (dec / 'model.safetensors').exists():
        raise SystemExit(f'decoder not found at {dec}; set CELLGEMMA_L1000_DECODER to rebuild')
    import importlib.util
    spec = importlib.util.spec_from_file_location('decoder_l1000_np', ROOT / 'bicr6' / 'decoder_l1000_np.py')
    # Importing executes load() on the default path. Point that path at dec via a symlink if needed.
    default = ROOT / 'bicr6' / 'decoders_l1000'
    made = False
    if not default.exists():
        default.symlink_to(dec)
        made = True
    try:
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
    finally:
        if made and default.is_symlink():
            default.unlink()
    reconstruct, GENES, GIDX, MDG = mod.reconstruct, mod.GENES, mod.GIDX, mod.MDG
    z = np.load(ROOT / 'bicr6' / 'bicr6_truth_l1000_level3.npz')
    assert list(z['genes']) == GENES
    ctrl = z['ctrl']
    sig = pd.read_csv(ROOT / 'two_arm' / 'inputs' / 'progression_signature.csv')
    sigv_full = np.full(len(GENES), np.nan)
    for g, d in zip(sig.gene.astype(str).str.upper(), sig.direction):
        if g in GIDX:
            sigv_full[GIDX[g]] = float(d)
    SM = np.isfinite(sigv_full)
    sigv = sigv_full[SM]
    prompts = [json.loads(l) for l in open(ROOT / 'bicr6' / 'prompts_bicr6_rdkit.jsonl')]
    drugs = sorted(p['pert_id'] for p in prompts)
    conc = {p['pert_id']: p['concentration'] for p in prompts}
    recs = []
    for name in ('completions_bicr6_rdkit.jsonl', 'completions_bicr6_fullplate.jsonl'):
        recs += [json.loads(l) for l in open(ROOT / 'bicr6' / name) if l.strip()]
    by = {d: {} for d in drugs}
    for r in recs:
        if r['baseline'] != 'BICR6_l1000_level3':
            continue
        d = r['pert_id']
        if d in by and r['concentration'] == conc[d] and r['draw'] not in by[d]:
            by[d][r['draw']] = r
    for d in drugs:
        if any(k not in by[d] for k in range(NDRAW)):
            raise SystemExit(f'{d} is missing a scoring draw')
    pred = np.empty((len(drugs), NDRAW, int(SM.sum())), np.float64)
    for i, d in enumerate(drugs):
        for k in range(NDRAW):
            _, vec, _ = reconstruct([by[d][k]['content']], ctrl)
            pred[i, k] = vec[SM]
        if (i + 1) % 20 == 0:
            print(f'reconstructed {i + 1}/{len(drugs)}', flush=True)
    pc = pd.read_csv(PC)
    if list(pc.drug) != drugs:
        raise SystemExit('per_compound.csv drug order is not sorted pert_id')
    rev_truth = pc.rev_truth.to_numpy(float)
    rev_obs = _rev_matrix(pred.mean(axis=1), sigv)
    rho = float(spearmanr(rev_obs, rev_truth).statistic)
    archived = float(spearmanr(pc.rev_pred_primary.to_numpy(float), pc.rev_truth.to_numpy(float)).statistic)
    rho2 = float(spearmanr(rev_obs, pc.rev_truth.to_numpy(float)).statistic)
    max_abs = float(np.max(np.abs(rev_obs - pc.rev_pred_primary.to_numpy(float))))
    a = pc.rev_pred_primary.to_numpy(float)
    print(f'rebuilt rho={rho:.10f} archived={archived:.10f} max|drev|={max_abs:.3e}')
    # Eight archived PRIMARY reversals are exact ties. Rebuilding in float64
    # moves one pair by ~1e-17 and changes a midrank, which shifts Spearman by
    # ~2e-4. The vectors match; the published ρ is the archived value.
    if max_abs > 1e-8:
        worst = int(np.argmax(np.abs(rev_obs - a)))
        raise SystemExit(f'mismatch at {drugs[worst]} rebuilt {rev_obs[worst]} archived {a[worst]}')
    np.savez_compressed(NPZ, drugs=np.array(drugs), pred_sig=pred, sigv=sigv, rev_truth=rev_truth,
                        rebuilt_rho=rho, archived_rho=archived)
    print(f'wrote {NPZ}')


def bootstrap():
    drugs, pred, sigv, rev_truth = load_cache()
    pred = pred.astype(np.float64)
    sigv = sigv.astype(np.float64)
    n, nd, _ = pred.shape
    assert n == 119 and nd == NDRAW
    rev_full = _rev_matrix(pred.mean(axis=1), sigv)
    rho = float(spearmanr(rev_full, rev_truth).statistic)
    pc = pd.read_csv(PC)
    archived_rho = float(spearmanr(pc.rev_pred_primary.to_numpy(float), pc.rev_truth.to_numpy(float)).statistic)
    if np.max(np.abs(rev_full - pc.rev_pred_primary.to_numpy(float))) > 1e-8:
        raise SystemExit('cache PRIMARY reversals do not match per_compound.csv')
    rng = np.random.default_rng(SEED)
    boots = np.empty(NBOOT)
    for b in range(NBOOT):
        di = rng.integers(0, n, n)
        ki = rng.integers(0, nd, nd)
        means = pred[di][:, ki].mean(axis=1)
        rev_b = _rev_matrix(means, sigv)
        boots[b] = spearmanr(rev_b, rev_truth[di]).statistic
        if (b + 1) % 1000 == 0:
            print(f'bootstrap {b + 1}/{NBOOT}', flush=True)
    lo, hi = np.percentile(boots, [2.5, 97.5])
    out = {
        'statistic': 'PRIMARY Spearman, rev(MDG + mean residual) vs measured reversal',
        'n_compounds': int(n),
        'n_draws': int(nd),
        'n_bootstrap': NBOOT,
        'seed': SEED,
        'method': (
            'Post hoc sensitivity, not the pre-registered analysis. Each replicate resamples '
            'the 119 compounds with replacement and, independently, the 16 scoring-draw indices, '
            'applying that draw sample identically to every compound (16 clusters). Prediction is '
            'rev(mean of MDG+residual over the resampled draws). Truth reversals are the archived '
            'values and follow the compound resample. Percentile 95% interval. With only 16 clusters '
            'the interval is wide and can be conservative or unstable. It does not overrule the '
            'pre-registered verdict. The label-permutation null is unaffected by seed sharing.'
        ),
        'rho': rho,
        'archived_rho': archived_rho,
        'ci95': [float(lo), float(hi)],
        'ci95_reported_3dp': [float(f'{lo:.3f}'), float(f'{hi:.3f}')],
        'rho_published': archived_rho,
        'ci_excludes_zero': bool(lo > 0 or hi < 0),
        'fraction_replicates_positive': float(np.mean(boots > 0)),
    }
    summary = json.loads((ROOT / 'bicr6' / 'fullplate' / 'results_fullplate_119x16' / 'summary.json').read_text())
    out['drug_level_bootstrap_95ci_archived'] = summary['PRIMARY_MDG_plus_residual']['drug_bootstrap_95ci']
    OUT.write_text(json.dumps(out, indent=2) + '\n')
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    if '--rebuild' in sys.argv:
        rebuild_cache()
    elif not NPZ.exists():
        raise SystemExit(f'{NPZ} is missing; rerun with --rebuild and CELLGEMMA_L1000_DECODER')
    bootstrap()
