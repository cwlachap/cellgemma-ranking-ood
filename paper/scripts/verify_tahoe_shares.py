#!/usr/bin/env python3
"""Recompute the Tahoe DMSO per-line ribosomal / MT count shares (dok_fix/tahoe_dmso_linear1543_50lines.parquet; 47 lines present)."""
import pandas as pd, numpy as np, json
from pathlib import Path
T = pd.read_parquet(Path(__file__).resolve().parents[2] / 'dok_fix/tahoe_dmso_linear1543_50lines.parquet')
ribo = [g for g in T.index if (g.startswith(('RPL', 'RPS')) and len(g) > 3 and g[3].isdigit()) or g.startswith('RPLP') or g == 'RPSA']
ribo = [g for g in ribo if not g.startswith('RPS6K')]
mt = [g for g in T.index if g.startswith('MT-')]
r = T.loc[ribo].sum() / T.sum(); m = T.loc[mt].sum() / T.sum()
out = dict(n_lines=T.shape[1], ribo_median=float(r.median()), ribo_range=[float(r.min()), float(r.max())], MT_median=float(m.median()), MT_range=[float(m.min()), float(m.max())], n_ribo_genes=len(ribo))
json.dump(out, open(Path(__file__).resolve().parents[2] / 'paper/data/tahoe_shares.json', 'w'), indent=1); print(out)
