"""BICR6 L1000 arm: control profile, measured truth, prompts. New files only (open mode 'x')."""
import json, hashlib, numpy as np, pandas as pd
import os; R=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'  # repo root
md=json.load(open('decoders_l1000/mean_delta_global.json'))
GENES=[g.upper() for g in md]; MDG=np.array([md[g] for g in md],float)
t=np.load('l3_trtcp_bicr6.npz'); c=np.load('l3_ctl_bicr6.npz'); assert (t['rid']==c['rid']).all()
gi=pd.read_csv('geneinfo_beta.txt',sep='\t',dtype=str).set_index('gene_id')
sym=[s.upper() for s in gi.loc[t['rid'],'gene_symbol']]
row={s:i for i,s in enumerate(sym)}; idx=np.array([row[g] for g in GENES])  # all 11923 map (case-insensitive)
X=t['X'][:,idx].astype(float); C=c['X'][:,idx].astype(float)
ctrl=C.mean(0)
s=pd.read_csv(R+'oral_line_search/raw/lincs2020_bicr6_trtcp_siginfo.tsv',sep='\t',dtype=str)
s=s[s.det_plates=='ASG002_BICR6_24H_X1_B35'].copy()
s['sample_id']=s.distil_ids
pos={cid:i for i,cid in enumerate(t['cid'])}; s=s[s.pert_type=='trt_cp']
s['row']=s.sample_id.map(pos); assert s.row.notna().all()
T={sid:X[int(r)]-ctrl for sid,r in zip(s.sig_id,s.row)}
np.savez_compressed('bicr6_truth_l1000_level3.npz', genes=np.array(GENES), ctrl=ctrl, mdg=MDG,
    sig_ids=np.array(list(T)), truth=np.stack(list(T.values())), dmso=C)
import os
if not os.path.exists('control_BICR6_l1000_level3_dmso13.json'): json.dump(dict(zip(GENES,ctrl.tolist())), open('control_BICR6_l1000_level3_dmso13.json','x'))
meta=s[['sig_id','cmap_name','pert_id','pert_dose','pert_idose','qc_pass','sample_id']].copy()
meta.to_csv('bicr6_signatures.tsv',sep='\t',index=False)
# prompts
ci=pd.read_csv('compoundinfo_beta.txt',sep='\t',dtype=str)
smi=ci.dropna(subset=['canonical_smiles']).groupby('pert_id').canonical_smiles.first()
PRE=("Examine how the single-cell sample, captured in 'Source:', responds transcriptionally to the perturbation under the stated "
     "experimental conditions. You are given the dataset-wide average prediction in 'Mean Global prediction:' and you need to predict "
     "the residual from that mean to the true final expression.")
def top(v,k=1000):
    o=np.argsort(-v,kind='stable'); return ' '.join(GENES[i] for i in o if v[i]>0)[:10**9].split()[:k]
src=' '.join(top(ctrl)); mg=' '.join(top(np.maximum(0.0,ctrl+MDG)))
PRIMARY=['afatinib','atorvastatin','calcitriol','erlotinib','gefitinib','panobinostat','selumetinib','trametinib','vorinostat','palbociclib']
def conc_str(idose):
    v=float(idose.split()[0]); return f'{v:.1f} uM' if v>=10 else f'{v:g} uM'
rows=[]
for _,r in meta.iterrows():
    if r.qc_pass!='1': continue
    rows.append(r)
sel=pd.DataFrame(rows)
# dose closest to 5 uM on log scale: 10 uM if present (qc pass), else 1.11 uM
def pick(g):
    v=g.pert_idose.str.split().str[0].astype(float)
    return g.loc[(np.log(v/5.0)).abs().idxmin()]
chosen=pd.DataFrame([pick(g) for _,g in sel.groupby('cmap_name')])
chosen['tier']=np.where(chosen.cmap_name.isin(PRIMARY),'primary','secondary')
chosen['smiles']=chosen.pert_id.map(smi)
with open('prompts_bicr6.jsonl','x') as fh:
    for _,r in chosen.sort_values(['tier','cmap_name']).iterrows():
        if pd.isna(r.smiles): print('no smiles', r.cmap_name); continue
        pt=f"Drug name: {r.cmap_name}\nDrug SMILES: {r.smiles}\nConcentration: {conc_str(r.pert_idose)}"
        p=f"<|turn>user\n{PRE}\n\n{pt}\n\nSource: {src}\n\nMean Global prediction: {mg}\nTarget: <turn|>\n<|turn>model\n"
        fh.write(json.dumps(dict(baseline='BICR6_l1000_level3', pert_id=r.cmap_name, sig_id=r.sig_id, tier=r.tier,
              concentration=conc_str(r.pert_idose), prompt=p, prompt_sha=hashlib.sha256(p.encode()).hexdigest()[:16]))+'\n')
print(chosen.tier.value_counts()); print(chosen[chosen.tier=='primary'][['cmap_name','pert_idose','sig_id','smiles']].to_string())
print('Source top20:', src.split()[:20]); print('MG top20:', mg.split()[:20])
