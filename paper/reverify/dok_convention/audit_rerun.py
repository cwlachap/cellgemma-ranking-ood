"""DOK Source convention audit (2026-12-05). CPU only. Reads existing files; writes only into this folder.
Steps: (1) reproduce stored DOK builds bit-for-bit; (2) characterise the length convention of each input;
(3) build a corrected DOK (FPKM, i.e. length-normalised like DepMap TPM, x the existing Tahoe/DepMap platform factor);
(4) similarity of every Source to the 47 Tahoe DMSO line Sources with the dok_fix metric (Kendall tau on shared genes);
(5) benchmarks on the 47 Tahoe lines that also have DepMap TPM (leave-one-line-out factor)."""
import json, re, numpy as np, pandas as pd
from scipy.stats import spearmanr, kendalltau
import os; R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))) + '/'  # repo root
OUT = R + 'paper/reverify/dok_convention/'
md = {k.upper(): float(v) for k, v in json.load(open(os.environ.get('CELLGEMMA_TAHOE_MDG', '/workspace/cellgemma-screen/data/mean_delta_global.tahoe.json'))).items()}
tah = list(md); mdv = np.array([md[g] for g in tah]); G = np.array(tah)
Tl = pd.read_parquet(R + 'dok_fix/tahoe_dmso_linear1543_50lines.parquet'); assert list(Tl.index) == tah
Dl = pd.read_parquet(R + 'dok_fix/depmap_tpm_linear1543_matched_lines.parquet'); assert list(Dl.index) == tah and list(Dl.columns) == list(Tl.columns)
LINES = list(Tl.columns); PC = 0.005
d = pd.read_pickle(R + 'dok_readiness/gse324461_mapped.pkl')
gl = d[d.final.isin(set(tah))].groupby('final').gene_length.max().reindex(tah)
def ribo(g): return (bool(re.match(r'^(RPL|RPS)\d', g)) and not g.startswith('RPS6K')) or g.startswith('RPLP') or g == 'RPSA'
RB = np.array([ribo(g) for g in tah]); MT = np.char.startswith(G, 'MT-'); KRT = np.array([bool(re.match(r'^KRT\d', g)) for g in tah])
def load(p):
    dd = json.load(open(p)); return pd.Series({g.upper(): v for g, v in dd.items()}, dtype=float).reindex(tah).fillna(0.0).values
def lin1543(ctrl_log):
    l = np.expm1(ctrl_log); return l / l.sum() * 1543
def top_argsort(v, k=1000):          # card / dok_fix convention
    v = np.asarray(v); o = np.argsort(v)[::-1]; return [tah[i] for i in o if v[i] > 0][:k]
def top_stable(v, k=1000):           # build_dok.py convention (pandas stable, Tahoe order among ties)
    s = pd.Series(np.asarray(v), index=tah); s = s[s > 0]; return s.sort_values(ascending=False, kind='stable').index[:k].tolist()
def factor(exclude=None):
    cols = [c for c in LINES if c != exclude]
    return np.log((Tl[cols] + PC) / (Dl[cols] + PC)).median(axis=1).values
F_ALL = factor()
TSRC = {l: top_argsort(Tl[l].values) for l in LINES}
def sim(src, exclude=None, self_line=None):
    pos = {g: i for i, g in enumerate(src)}; res = []
    for l, t in TSRC.items():
        if l == exclude: continue
        pt = {g: i for i, g in enumerate(t)}; common = [g for g in src if g in pt]
        tau = kendalltau([pos[g] for g in common], [pt[g] for g in common])[0]
        res.append((tau, l, len(common), len(set(src[:100]) & set(t[:100]))))
    res.sort(reverse=True)
    out = dict(max_kendall=round(res[0][0], 3), nearest=res[0][1], second_kendall=round(res[1][0], 3),
               median_kendall=round(float(np.median([r[0] for r in res])), 3),
               max_overlap1000=max(r[2] for r in res), median_overlap1000=float(np.median([r[2] for r in res])),
               max_top100_overlap=max(r[3] for r in res))
    if self_line is not None:
        s = [r for r in res if r[1] == self_line][0]; o = [r for r in res if r[1] != self_line]
        out.update(self_kendall=round(s[0], 3), self_overlap1000=s[2], nearest_other_kendall=round(o[0][0], 3), nearest_other=o[0][1])
    return out
def comp(ctrl_log, src):
    l = lin1543(ctrl_log); L = np.array([gl.get(g, np.nan) for g in src], float)
    ok = (ctrl_log > 0) & gl.notna().values
    return dict(nonzero=int((ctrl_log > 0).sum()), MT_pct=round(100 * l[MT].sum() / 1543, 2), ribo_pct=round(100 * l[RB].sum() / 1543, 2),
                KRT_pct=round(100 * l[KRT].sum() / 1543, 2), src_ribo=sum(ribo(g) for g in src), src_MT=sum(g.startswith('MT-') for g in src),
                src_KRT=sum(bool(re.match(r'^KRT\d', g)) for g in src), src_top100_median_exonlen=int(np.nanmedian(L[:100])),
                src_top1000_median_exonlen=int(np.nanmedian(L)),
                expr_vs_log_exonlen_spearman=round(spearmanr(ctrl_log[ok], np.log(gl.values[ok]))[0], 3),
                top20=' '.join(src[:20]))
log = {}
# ---------- STEP 1: reproduce stored DOK builds ----------
rep = ['N1', 'N2', 'N3']
x = d[d.final.isin(set(tah))].copy()
fpkm = pd.Series(x[rep].mean(axis=1).values, index=x.final.values).groupby(level=0).max().reindex(tah).fillna(0).clip(lower=0).values
lenadj = pd.Series((x[rep].mean(axis=1) * x.gene_length).values, index=x.final.values).groupby(level=0).max().reindex(tah).fillna(0).clip(lower=0).values
def tolog(v): return np.log1p(v / v.sum() * 1543.0)
B = R + 'dok_readiness/baselines/'
stored = {k: load(B + f'control_{k}.json') for k in ['DOK_lenadj_corr', 'DOK_fpkm_corr', 'DOK_lenadj_corr_tahoecal', 'DOK_GSE224317_counts', 'DOK_GSE224317_counts_tahoecal']}
rec_lenadj = tolog(lenadj); rec_fpkm = tolog(fpkm)
rec_tc = np.log1p((lambda y: y / y.sum() * 1543)(lin1543(stored['DOK_lenadj_corr']) * np.exp(F_ALL)))
log['repro_maxabs'] = {'DOK_lenadj_corr': float(np.abs(rec_lenadj - stored['DOK_lenadj_corr']).max()),
                       'DOK_fpkm_corr': float(np.abs(rec_fpkm - stored['DOK_fpkm_corr']).max()),
                       'DOK_lenadj_corr_tahoecal (=lenadj x exp(f))': float(np.abs(rec_tc - stored['DOK_lenadj_corr_tahoecal']).max())}
src_stored = json.load(open(B + 'cellsentence_DOK_lenadj_corr.json'))
log['repro_source_identical_DOK_lenadj_corr'] = src_stored == top_stable(stored['DOK_lenadj_corr'])
log['repro_source_identical_DOK_lenadj_corr_tahoecal'] = json.load(open(B + 'cellsentence_DOK_lenadj_corr_tahoecal.json')) == top_argsort(stored['DOK_lenadj_corr_tahoecal'])
# ties in top 1000
def ties(v, src):
    vals = pd.Series(np.asarray(v), index=tah)[src]; return int(vals.duplicated(keep=False).sum())
# ---------- STEP 2: length convention of each input ----------
# DepMap TPM is length-normalised; FPKM is length-normalised; FPKM x exon length ~ counts (not length-normalised).
ok = gl.notna().values & ~MT & ~RB
f_vs_len = spearmanr(F_ALL[ok], np.log(gl.values[ok]))[0]
log['spearman_platform_factor_vs_log_exonlen (non-MT, non-ribo genes)'] = round(f_vs_len, 3)
q = pd.qcut(np.log(gl.values[ok]), 10); fb = pd.DataFrame({'bin': q, 'f': F_ALL[ok], 'len': gl.values[ok]}).groupby('bin', observed=True).agg(median_len=('len', 'median'), median_log_factor=('f', 'median'))
fb.to_csv(OUT + 'platform_factor_by_length_decile.csv')
# ---------- STEP 4: corrected build ----------
def calib(v_lin_tpm_like, f=F_ALL):
    y = (v_lin_tpm_like / v_lin_tpm_like.sum() * 1543) * np.exp(f); y = y / y.sum() * 1543; return np.log1p(y)
corr = calib(fpkm)
builds = {
  'SW900_tahoe (reference, EOS)': load(R + 'two_arm/baselines/control_anchor_SW_900_tahoe.json'),
  'SW900_depmap (CAP)': load(R + 'two_arm/baselines/control_anchor_SW_900.json'),
  'SW900_depmap_tahoecal (EOS 2/2; factor incl. SW 900)': load(R + 'two_arm/baselines/control_anchor_SW_900_depmap_tahoecal.json'),
  'DOK_lenadj_corr (CAP, current primary)': stored['DOK_lenadj_corr'],
  'DOK_fpkm_corr (built, never calibrated)': stored['DOK_fpkm_corr'],
  'DOK_lenadj_corr_tahoecal (CAP)': stored['DOK_lenadj_corr_tahoecal'],
  'DOK_GSE224317_counts_tahoecal (CAP)': stored['DOK_GSE224317_counts_tahoecal'],
  'NEW DOK_fpkm_corr_tahoecal': corr,
}
# replicate-level corrected builds
for r in rep:
    v = pd.Series(x[r].values, index=x.final.values).groupby(level=0).max().reindex(tah).fillna(0).clip(lower=0).values
    builds[f'NEW DOK_fpkm_corr_tahoecal_{r}'] = calib(v)
# GSE224317 counts, length-normalised with GSE324461 exon length, then calibrated (sensitivity)
g2 = pd.read_csv(R + 'dok_readiness/public_dok/GSE224317_Counts_allsamples_anno.txt.gz', sep='\t')
c2 = g2[['DOK-SH-1', 'DOK-SH-2', 'DOK-SH-3']].mean(axis=1); c2.index = g2['id'].astype(str).str.upper()
c2 = c2.groupby(level=0).max()
old224 = stored['DOK_GSE224317_counts']; present = old224 > 0
cnt = lin1543(old224)  # stored counts build (symbol-mapped, scaled); divide by exon length
L = gl.values.copy(); has = ~np.isnan(L)
v224 = np.where(has, cnt / np.where(has, L, 1) * 1000, 0.0)
builds['NEW DOK_GSE224317_counts_perkb_tahoecal (sensitivity)'] = calib(v224)
log['GSE224317_genes_with_counts_but_no_length_dropped'] = int((present & ~has).sum())
rows = []
for k, v in builds.items():
    src = top_argsort(v)
    selfl = 'SW 900' if k.startswith('SW900') else None
    r = dict(build=k, **sim(src, self_line=selfl), **comp(v, src), ties_in_top1000=ties(v, src))
    rows.append(r)
S = pd.DataFrame(rows); S.to_csv(OUT + 'similarity_before_after.csv', index=False)
# Spearman between old and new DOK (biology preserved?)
log['spearman_new_vs_DOK_lenadj_corr_all_genes'] = round(spearmanr(corr, stored['DOK_lenadj_corr'])[0], 3)
log['spearman_new_vs_DOK_lenadj_corr_tahoecal'] = round(spearmanr(corr, stored['DOK_lenadj_corr_tahoecal'])[0], 3)
ns = top_argsort(corr); os_ = top_argsort(stored['DOK_lenadj_corr_tahoecal']); o0 = top_argsort(stored['DOK_lenadj_corr'])
log['source_overlap_new_vs_lenadj_tahoecal'] = len(set(ns) & set(os_)); log['source_overlap_new_vs_lenadj_corr'] = len(set(ns) & set(o0))
log['new_KRT_ranks'] = {g: (ns.index(g) + 1 if g in ns else None) for g in ['KRT17', 'KRT14', 'KRT5', 'KRT6A', 'KRT16', 'TP63', 'EGFR', 'SFN']}
# ---------- STEP 5 benchmark: same pipeline on the 47 Tahoe lines with DepMap TPM (leave-one-line-out factor) ----------
bench = []
for l in LINES:
    fl = factor(exclude=l)
    dep = Dl[l].values
    raw_src = top_argsort(np.log1p(dep))
    cal_src = top_argsort(calib(dep, fl))
    # emulate the DOK bug: TPM x exon length (count-like) then factor
    dl = np.where(has, dep * np.where(has, L, 0), 0.0)
    bug_src = top_argsort(calib(dl, fl))
    tahoe_other = sim(TSRC[l], exclude=l)
    a = sim(raw_src, self_line=l); b = sim(cal_src, self_line=l); c = sim(bug_src, self_line=l)
    bench.append(dict(line=l, raw_self=a['self_kendall'], raw_nearest_other=a['nearest_other_kendall'],
                      cal_self=b['self_kendall'], cal_nearest_other=b['nearest_other_kendall'], cal_nearest_other_line=b['nearest_other'],
                      lenbug_self=c['self_kendall'], lenbug_nearest_other=c['nearest_other_kendall'],
                      tahoe_line_vs_nearest_other_tahoe=tahoe_other['max_kendall'], tahoe_nearest_other=tahoe_other['nearest']))
Bm = pd.DataFrame(bench); Bm.to_csv(OUT + 'benchmark_47_lines_loo.csv', index=False)
log['benchmark_medians'] = Bm.select_dtypes('number').median().round(3).to_dict()
log['benchmark_frac_ge_0.426'] = {c: round(float((Bm[c] >= 0.426).mean()), 3) for c in ['raw_self', 'cal_self', 'lenbug_self', 'cal_nearest_other', 'tahoe_line_vs_nearest_other_tahoe']}
# SW 900 with LOO factor (leakage-free)
sw = Bm[Bm.line == 'SW 900'].iloc[0].to_dict(); log['SW900_LOO'] = sw
# rarity of DOK top genes in Tahoe sources
freq = pd.read_csv(R + 'dok_fix/tahoe_source_frequency_47lines.csv', index_col=0).iloc[:, 0]
def rare(src, n=100): return int(sum(freq.get(g, 0) < 0.1 for g in src[:n]))
log['top100_genes_in_<10pct_of_Tahoe_line_sources'] = {k: rare(top_argsort(v)) for k, v in builds.items()}
log['new_top100_rare_genes'] = [g for g in ns[:100] if freq.get(g, 0) < 0.1]
log['old_lenadj_corr_top100_rare_genes'] = [g for g in o0[:100] if freq.get(g, 0) < 0.1]
log['ties'] = {k: ties(v, top_argsort(v)) for k, v in builds.items()}
# tie-break: stable vs argsort source identical as sets?
for k in ['DOK_lenadj_corr (CAP, current primary)', 'NEW DOK_fpkm_corr_tahoecal']:
    a, b = top_stable(builds[k]), top_argsort(builds[k]); log[f'tiebreak_{k}'] = dict(same_set=set(a) == set(b), same_order=a == b, positions_differ=int(sum(p != q for p, q in zip(a, b))))
json.dump(log, open(OUT + 'audit_log.json', 'w'), indent=1, default=str)
# ---------- write NEW corrected files (no overwrite) ----------
import os
for name, v in [('DOK_fpkm_corr_tahoecal', corr)]:
    for kind, obj in [('control', {g: float(z) for g, z in zip(tah, v)}), ('cellsentence', top_argsort(v)), ('meanglobal', top_argsort(np.maximum(0.0, v + mdv)))]:
        p = OUT + f'{kind}_{name}.json'
        if not os.path.exists(p): json.dump(obj, open(p, 'x'))
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 40)
print(S.drop(columns=['top20']).to_string(index=False)); print(json.dumps(log, indent=1, default=str))
