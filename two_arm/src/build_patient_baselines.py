#!/usr/bin/env python3
"""Build patient leukoplakia EPITHELIAL pseudobulk baselines (raw UMI counts pooled per sample),
then CellGemma Tahoe-scale control vectors: subset to Tahoe gene set, scale to 1543, log1p
(same recipe as /workspace/cellgemma-screen/scripts/build_baselines.py).

GSE181919: uses the authors' cell-type labels (tissue.type == 'LP' & cell.type == 'Epithelial.cells').
GSE196296: no cell-type labels deposited -> marker-based epithelial call (documented below).
"""
import csv, gzip, io, json, tarfile
from pathlib import Path
import numpy as np, pandas as pd
from scipy.io import mmread
from scipy import sparse

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT.parent / "data" / "patient_opmd"
OUT = ROOT / "baselines"; OUT.mkdir(exist_ok=True)
tahoe_genes = [g.upper() for g in json.loads(Path(__import__("os").environ.get("CELLGEMMA_TAHOE_MDG", "/workspace/cellgemma-screen/data/mean_delta_global.tahoe.json")).read_text())]
TSET = set(tahoe_genes)
report = {}

def to_control(counts: pd.Series):
    v = counts.copy(); v.index = [str(i).upper() for i in v.index]
    v = v.groupby(level=0).sum()
    kept = [g for g in tahoe_genes if g in v.index]
    v = v.reindex(kept).clip(lower=0).fillna(0.0)
    ctrl = np.log1p(v / v.sum() * 1543.0)
    sent = ctrl[ctrl > 0].sort_values(ascending=False).index[:1000].tolist()
    return ctrl, sent, len(kept)

def save(name, ctrl, sent, info):
    (OUT / f"control_{name}.json").write_text(json.dumps({k: float(x) for k, x in ctrl.items()}))
    (OUT / f"cellsentence_{name}.json").write_text(json.dumps(sent))
    report[name] = info | {"top15": sent[:15]}

# ---------------- GSE181919 ----------------
rows = list(csv.reader(gzip.open(ROOT.parent / "data" / "GSE181919_Barcode_metadata.txt.gz", "rt"), delimiter="\t"))
meta = pd.DataFrame([r[1:] for r in rows[1:]], columns=rows[0]); meta.index = [r[0] for r in rows[1:]]
hdr = gzip.open(SRC / "GSE181919_UMI_counts.txt.gz", "rt").readline().rstrip("\n").split("\t")
cells = [c.replace(".", "-") for c in hdr]
colidx = {c: i for i, c in enumerate(cells)}
lp_epi = meta[(meta["tissue.type"] == "LP") & (meta["cell.type"] == "Epithelial.cells")]
nl_epi = meta[(meta["tissue.type"] == "NL") & (meta["cell.type"] == "Epithelial.cells")]
groups = {}
for sid, sub in lp_epi.groupby("sample.id"):
    groups[f"LP181919_{sid}"] = [colidx[b] for b in sub.index if b in colidx]
groups["LP181919_pooled"] = [i for k, v in groups.items() if k.startswith("LP181919_") for i in v]
groups["NL181919_normal_epithelial_pooled"] = [colidx[b] for b in nl_epi.index if b in colidx]
want = sorted(set(i for v in groups.values() for i in v))
# column i in data rows corresponds to header index i (header has no row-name column)
usecols = [0] + [i + 1 for i in want]
import csv as _csv
want_set=set(want)
genes=[]; sums={g: [] for g in groups}
pos_in_want={orig:j for j,orig in enumerate(want)}
with gzip.open(SRC / "GSE181919_UMI_counts.txt.gz", "rt") as fh:
    fh.readline()
    for line in fh:
        parts=line.rstrip("\n").split("\t")
        genes.append(parts[0])
        vals=[float(parts[i+1]) for i in want]
        for g, idxs in groups.items():
            sums[g].append(sum(vals[pos_in_want[i]] for i in idxs))
for gname, idxs in groups.items():
    pooled = pd.Series(sums[gname], index=genes)
    ctrl, sent, kept = to_control(pooled)
    save(gname, ctrl, sent, {"dataset": "GSE181919", "n_epithelial_cells": len(idxs),
                             "total_umis_all_genes": int(pooled.sum()), "tahoe_genes_covered": kept,
                             "label_source": "authors' barcode metadata (cell.type)"})

# ---------------- GSE196296 ----------------
EPI = ["KRT5", "KRT14", "KRT17", "KRT6A", "KRT13", "KRT4", "EPCAM", "SFN", "KRT15"]
IMM = ["PTPRC"]
FIB = ["COL1A1", "DCN", "LUM"]
ENDO = ["PECAM1", "VWF"]
for gsm, les in [("GSM5870060", "LesionA"), ("GSM5870062", "LesionB"), ("GSM5870063", "LesionC")]:
    feats = pd.read_csv(SRC / f"{gsm}_{les}_features.tsv.gz", sep="\t", header=None)
    M = mmread(gzip.open(SRC / f"{gsm}_{les}_matrix.mtx.gz")).tocsc()  # genes x cells
    syms = feats[1].astype(str).str.upper().values
    n_umi = np.asarray(M.sum(axis=0)).ravel()
    n_genes = np.asarray((M > 0).sum(axis=0)).ravel()
    def marker_counts(markers):
        idx = [i for i, s in enumerate(syms) if s in markers]
        return np.asarray(M[idx, :].sum(axis=0)).ravel()
    epi_c, imm_c, fib_c, endo_c = marker_counts(EPI), marker_counts(IMM), marker_counts(FIB), marker_counts(ENDO)
    qc = (n_genes >= 200) & (n_umi >= 500)
    epi = qc & (epi_c >= 2) & (imm_c == 0) & (fib_c == 0) & (endo_c == 0)
    pooled = np.asarray(M[:, epi].sum(axis=1)).ravel()
    s = pd.Series(pooled, index=syms)
    ctrl, sent, kept = to_control(s)
    save(f"PVL196296_{les}", ctrl, sent, {"dataset": "GSE196296", "gsm": gsm, "barcodes_in_file": int(M.shape[1]),
        "cells_passing_qc": int(qc.sum()), "epithelial_cells_called": int(epi.sum()),
        "total_umis_all_genes": int(pooled.sum()), "tahoe_genes_covered": kept,
        "label_source": "marker-based: QC n_genes>=200 & UMIs>=500; epithelial markers (%s) total>=2; PTPRC=COL1A1=DCN=LUM=PECAM1=VWF=0" % ",".join(EPI)})
# pooled PVL
(OUT / "patient_baseline_report.json").write_text(json.dumps(report, indent=2))
for k, v in report.items():
    print(k, {kk: vv for kk, vv in v.items() if kk not in ("top15",)}, "top:", v["top15"][:8])
