import json,numpy as np,pandas as pd
from scipy.stats import spearmanr, kendalltau
import os; R=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'  # repo root
Tl=pd.read_parquet('tahoe_dmso_linear1543_50lines.parquet'); tah=list(Tl.index)
d=pd.read_pickle(R+'dok_readiness/gse324461_mapped.pkl')
gl=d.groupby(d.final.astype(str).str.upper()).gene_length.max().reindex(tah)
def split(p):
    a=p.index('\n\nSource: ')+len('\n\nSource: ')
    b=p.index('\n\nMean Global prediction: ')
    c=b+len('\n\nMean Global prediction: '); dd=p.index('\nTarget: ')
    return p[a:b].split(), p[c:dd].split()
S={}
for p in ['prompts_mix_celecoxib.jsonl','prompts_shrink_celecoxib.jsonl','prompts_gse224317_celecoxib.jsonl','prompts_partial_alpha.jsonl','prompts_consensus_celecoxib.jsonl','prompts_gene_swap_celecoxib.jsonl','prompts_splice_celecoxib.jsonl']:
    for l in open(p):
        r=json.loads(l); S[r['baseline']]=split(r['prompt'])
for k,p in {'SW900_tahoe':R+'two_arm/prompts/prompts_anchor_SW_900_tahoe.jsonl','SW900_depmap':R+'two_arm/prompts/prompts_anchor_SW_900.jsonl','DOK_lenadj_corr':R+'dok_readiness/prelim_run/prompts_DOK_lenadj_corr_8drug_5uM.jsonl','DOK_tahoecal':"prompts_DOK_lenadj_corr_tahoecal_8drug_5uM.jsonl",'SW900_depmap_tahoecal':'prompts_anchor_SW_900_depmap_tahoecal_8drug_5uM.jsonl'}.items():
    S[k]=split(json.loads(open(p).readline())['prompt'])
tls={l:[tah[i] for i in np.argsort(-Tl[l].values) if Tl[l].values[i]>0][:1000] for l in Tl.columns}
def ribo(g): return (g.startswith(('RPL','RPS')) and len(g)>3 and g[3].isdigit()) or g.startswith('RPLP')
res={'mix_DOKtahoecal_SW900tahoe_w0.25':'CAP','mix_DOKtahoecal_SW900tahoe_w0.5':'EOS','mix_DOKtahoecal_SW900tahoe_w0.75':'EOS','DOK_lenadj_corr_tahoecal_a0.5':'CAP','DOK_lenadj_corr_tahoecal_a0.6':'CAP','DOK_lenadj_corr_tahoecal_a0.7':'CAP','DOK_tahoecal_shrinkT_a0.35':'?','DOK_tahoecal_shrinkT_a0.5':'?','DOK_GSE224317_counts':'?','DOK_GSE224317_counts_tahoecal':'?','SW900_tahoe':'EOS','SW900_depmap_tahoecal':'EOS','splice_SW900src_DOKmg':'EOS','sw900src_plus_DOKkeratins':'EOS','sw900src_plus_rareDOKtop60':'EOS',
     'SW900_depmap':'CAP','DOK_lenadj_corr':'CAP','DOK_tahoecal':'CAP','splice_DOKsrc_SW900mg':'CAP','doksrc_minus_rareDOKtop60':'CAP','DOK_tahoecal_consensus_g1.0':'CAP','DOK_tahoecal_consensus_g1.5':'CAP'}
rows=[]
for k,v in res.items():
    s,m=S[k]
    pos={g:i for i,g in enumerate(s)}
    # rank concordance with each Tahoe-line source on shared genes
    taus=[]
    for t in tls.values():
        pt={g:i for i,g in enumerate(t)}
        common=[g for g in s if g in pt]
        taus.append(kendalltau([pos[g] for g in common],[pt[g] for g in common])[0])
    L=np.array([gl.get(g,np.nan) for g in s],dtype=float)
    rows.append(dict(result=v,baseline=k,overlap=np.median([len(set(s)&set(t)) for t in tls.values()]),
        kendall_to_tahoe_lines=round(np.median(taus),3),
        ribo=sum(ribo(g) for g in s), MT=sum(g.startswith('MT-') for g in s), KRT=sum(g.startswith('KRT') for g in s),
        median_len_top100=int(np.nanmedian(L[:100])), len_rank_rho=round(spearmanr(np.arange(len(s))[~np.isnan(L)],np.log(L[~np.isnan(L)]))[0],3)))
df=pd.DataFrame(rows); pd.set_option('display.width',250)
print(df.to_string(index=False)); df.to_csv('source_features_diagnostics_v2.csv',index=False)

# nearest single Tahoe line
from scipy.stats import kendalltau as KT
rows2=[]
for k,v in res.items():
    s,_=S[k]; pos={g:i for i,g in enumerate(s)}; best=[]
    for ln,t in tls.items():
        pt={g:i for i,g in enumerate(t)}; common=[g for g in s if g in pt]
        best.append((KT([pos[g] for g in common],[pt[g] for g in common])[0], len(common), ln))
    best.sort(reverse=True); ov=sorted([b[1] for b in best],reverse=True)
    top100=set(s[:100]); ov100=max(len(top100&set(t[:100])) for t in tls.values())
    rows2.append(dict(result=v,baseline=k,max_kendall=round(best[0][0],3),nearest=best[0][2],second=round(best[1][0],3),max_overlap=ov[0],max_top100_overlap=ov100))
print(pd.DataFrame(rows2).to_string(index=False)); pd.DataFrame(rows2).to_csv('source_nearest_line_diagnostics.csv',index=False)
