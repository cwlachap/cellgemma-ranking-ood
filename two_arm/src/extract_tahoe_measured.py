#!/usr/bin/env python3
"""Build measured-truth tables for the anchor lines from Tahoe pseudobulk DE shards (already downloaded locally).

Per (line, drug, dose): pool plates by inverse-variance weighting on lfcSE (fallback: simple mean if SE missing).
Then residualize: measured_residual_lfc = pooled LFC - mean over the 14-drug panel of pooled LFC for that line & dose.
This mirrors CellGemma's residual-vs-mean-shift output. Genes with NaN LFC (undetected) are dropped.
Output: inputs/tahoe_measured/<line>__<drug>__<dose>.csv  (dose like '5.0_uM')
"""
import pyarrow.parquet as pq, numpy as np, pandas as pd, json, re
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
src = ROOT / "inputs/tahoe_measured/_anchor_panel_all_rows.parquet"
df = pq.read_table(src).to_pandas()
df = df[df.log2FoldChange.notna()]
df["gene"] = df.gene_name.str.upper()
panel = sorted({d["id"] for d in json.load(open(ROOT / "inputs/drug_panel.json"))})
def safe(s): return re.sub(r"[^A-Za-z0-9.+-]", "_", s)
rows = []
for (line, dose), sub in df.groupby(["Cell_Name_Vevo", "concentration"]):
    pooled = {}
    for drug, s2 in sub.groupby("drug"):
        w = 1.0 / np.square(s2.lfcSE.where(s2.lfcSE > 0))
        s2 = s2.assign(w=w)
        g = s2.groupby("gene")
        num = (s2.log2FoldChange * s2.w).groupby(s2.gene).sum()
        den = s2.w.groupby(s2.gene).sum()
        lfc = (num / den).where(den > 0, g.log2FoldChange.mean())
        pooled[drug] = pd.DataFrame({"log2FoldChange": lfc, "n_plates": g.plate.nunique(),
                                     "n_cells_trt": g.n_cells_trt.sum(), "padj_min": g.padj.min()})
    mean_shift = pd.concat([p.log2FoldChange for p in pooled.values()], axis=1).mean(axis=1)
    for drug, p in pooled.items():
        p = p.copy()
        p["mean_shift_lfc"] = mean_shift.reindex(p.index)
        p["residual_lfc"] = p.log2FoldChange - p.mean_shift_lfc
        name = f"{safe(line)}__{safe(drug)}__{dose:.2f}_uM"
        p.reset_index().to_csv(ROOT / "inputs/tahoe_measured" / f"{name}.csv", index=False)
        rows.append(dict(line=line, drug=drug, dose=dose, n_genes=len(p), n_plates=int(p.n_plates.max()),
                         n_cells_trt=int(p.n_cells_trt.sum()), n_sig_padj05=int((p.padj_min < 0.05).sum())))
rep = pd.DataFrame(rows)
rep.to_csv(ROOT / "inputs/tahoe_measured/measured_index.csv", index=False)
print(rep.to_string())
