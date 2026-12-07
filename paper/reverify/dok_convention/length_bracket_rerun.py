"""Bracket the unknown length convention: FPKM x exonlen^a, then Tahoe/DepMap factor. a=0 -> TPM-like (correct for the
factor); a=1 -> count-like (what DOK_lenadj_corr_tahoecal did). Same scan on DepMap TPM for 47 lines (LOO factor, self-kendall)."""
import json, numpy as np, pandas as pd
from scipy.stats import kendalltau
import os; R=os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))+'/'; OUT=R+'paper/reverify/dok_convention/'
md={k.upper():float(v) for k,v in json.load(open(os.environ.get('CELLGEMMA_TAHOE_MDG', '/workspace/cellgemma-screen/data/mean_delta_global.tahoe.json'))).items()}; tah=list(md)
Tl=pd.read_parquet(R+'dok_fix/tahoe_dmso_linear1543_50lines.parquet'); Dl=pd.read_parquet(R+'dok_fix/depmap_tpm_linear1543_matched_lines.parquet'); LINES=list(Tl.columns)
d=pd.read_pickle(R+'dok_readiness/gse324461_mapped.pkl'); x=d[d.final.isin(set(tah))]
gl=x.groupby('final').gene_length.max().reindex(tah); L=gl.values; has=~np.isnan(L); Lf=np.where(has,L,np.nanmedian(L))
fpkm=pd.Series(x[['N1','N2','N3']].mean(axis=1).values,index=x.final.values).groupby(level=0).max().reindex(tah).fillna(0).clip(lower=0).values
def top(v,k=1000):
    o=np.argsort(v)[::-1]; return [tah[i] for i in o if v[i]>0][:k]
TS={l:top(Tl[l].values) for l in LINES}
def tau(s,t):
    p={g:i for i,g in enumerate(s)}; q={g:i for i,g in enumerate(t)}; c=[g for g in s if g in q]; return kendalltau([p[g] for g in c],[q[g] for g in c])[0]
F=lambda ex=None: np.log((Tl[[c for c in LINES if c!=ex]]+0.005)/(Dl[[c for c in LINES if c!=ex]]+0.005)).median(axis=1).values
f=F(); A=[-0.5,-0.25,0,0.25,0.5,0.75,1.0,1.25]
rows=[]
for a in A:
    y=fpkm*Lf**a; y=y/y.sum()*1543*np.exp(f); s=top(y)
    ts=sorted(((tau(s,t),l) for l,t in TS.items()),reverse=True)
    rows.append(dict(a=a,DOK_max_kendall=round(ts[0][0],3),DOK_nearest=ts[0][1],DOK_median_kendall=round(float(np.median([t[0] for t in ts])),3)))
bench={a:[] for a in A}
for l in LINES[::3]:   # every 3rd line (16 lines) to keep CPU short
    fl=F(l)
    for a in A:
        y=Dl[l].values*Lf**a; y=y/y.sum()*1543*np.exp(fl); bench[a].append(tau(top(y),TS[l]))
for r in rows: r['bench16_median_self_kendall']=round(float(np.median(bench[r['a']])),3)
df=pd.DataFrame(rows); df.to_csv(OUT+'length_exponent_bracket.csv',index=False); print(df.to_string(index=False))
