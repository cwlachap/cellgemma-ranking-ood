"""SECONDARY ARM: structural characterization of capped primary-tissue draws (no truth available).
Degeneracy onset, draw-to-draw prefix reproducibility, drug specificity, similarity to the MDG prior,
with cultured-line (SW 900 Tahoe-baseline EOS) draws as the reference for every statistic."""
import itertools, numpy as np, pandas as pd, os
from lib import *

def ctrl_for(src, base):
    cands = [R + f'{src}/control_{base}.json', R + f'two_arm/baselines/control_{base}.json']
    if src == 'ribo_depletion_test': cands.insert(0, R + f'ribo_depletion_test/profiles/control_{base}.json')
    if src == 'tissue_culture_transform': cands.insert(0, R + f'tissue_culture_transform/profiles/control_{base}.json')
    cands.append(R + 'two_arm/baselines/control_anchor_SW_900_tahoe.json' if base in ('SW900_tahoe', 'anchor_SW_900_tahoe') else '/nonexistent')
    for c in cands:
        if os.path.exists(c): return c
    return None

recs = []
for src, f in [('oral_identity_test', 'completions_oral_identity.jsonl'), ('ribo_depletion_test', 'completions_ribo_depletion.jsonl'),
               ('tissue_culture_transform', 'completions_tissue_culture.jsonl'), ('two_arm/results/sw900_truth', 'completions.jsonl')]:
    for r in load_jsonl(R + src + '/' + f):
        b = r['baseline']
        if src.startswith('two_arm') and b == 'anchor_SW_900': continue  # used in primary arm
        kind = ('cultured_ref' if ('SW900' in b or 'SW_900' in b) else
                'cultured_other' if 'H596' in b else 'patient_or_DOK' if src.startswith('two_arm') else
                'tissue_raw' if src == 'oral_identity_test' else 'tissue_transformed')
        recs.append(dict(src=src.split('/')[0], baseline=b, tissue=b.split('__')[0], kind=kind, drug=r['pert_id'], draw=r['draw'], seed=r['seed'],
                         capped=r['stop_type'] != 'eos', text=r['content']))
# add SW900 Tahoe-baseline A6 EOS draws for Celecoxib/Rapamycin as the larger cultured reference
for r in load_jsonl(R + 'a6_panel/completions_a6_panel.jsonl'):
    if r['baseline'] == 'anchor_SW_900_tahoe' and r['pert_id'] in ('Celecoxib', 'Rapamycin') and r['stop_type'] == 'eos':
        recs.append(dict(src='a6_panel', baseline='anchor_SW_900_tahoe', tissue='anchor_SW_900_tahoe', kind='cultured_ref_A6', drug=r['pert_id'], draw=r['draw'],
                         seed=r['seed'], capped=False, text=r['content']))
df = pd.DataFrame(recs)
ctrlpath = {}
for (s, b) in df[['src', 'baseline']].drop_duplicates().itertuples(index=False):
    p = ctrl_for({'two_arm': 'two_arm/baselines', 'a6_panel': 'two_arm/baselines'}.get(s, s), b); ctrlpath[(s, b)] = p
df['ctrl'] = [ctrlpath[(s, b)] for s, b in zip(df.src, df.baseline)]
print(df.groupby(['src', 'kind', 'capped']).size()); print('missing ctrl:', df[df.ctrl.isna()][['src', 'baseline']].drop_duplicates().values.tolist())

# ---- 1. degeneracy profiles
rows, curves = [], []
for i, r in df.iterrows():
    dup, cum = degeneracy_profile(r.text)
    o5 = onset(dup, 50, 0.5); o8 = onset(dup, 50, 0.8); fd = int(np.argmax(dup)) if dup.any() else None
    rows.append(dict(idx=i, src=r.src, baseline=r.baseline, kind=r.kind, drug=r.drug, draw=r.draw, capped=r.capped, n_words=len(dup),
                     n_dup=int(dup.sum()), first_dup_pos=fd, onset_novel_lt0p8=o8, onset_novel_lt0p5=o5,
                     n_unique_total=len(first_mention(r.text)), final_cum_dup=float(cum[-1]) if len(cum) else np.nan))
    if r.capped:
        pos = np.arange(len(dup)); nov = 1 - pd.Series(dup.astype(float)).rolling(50, min_periods=50).mean().shift(-49).values
        curves.append(pd.DataFrame(dict(idx=i, kind=r.kind, pos=pos[::10], cum_dup=cum[::10], novel_win50=nov[::10])))
deg = pd.DataFrame(rows); deg.to_csv('tables/tissue_degeneracy_per_draw.csv', index=False)
pd.concat(curves).to_csv('tables/tissue_degeneracy_curves.csv', index=False)

# ---- 2/3/4. pairwise prefix similarity
NS = [25, 50, 100, 200, 300, 500, 800]
def signed_set(text, n): return {(g, s) for g, s in first_mention(text, n).items()}
def jacc(a, b): return len(a & b) / len(a | b) if (a | b) else np.nan
cache = {}
def resid(i, n):
    k = (i, n)
    if k not in cache:
        r = df.loc[i]; cache[k] = reconstruct_v2([prefix_text(r.text, n)], ctrl_vec(r.ctrl))[0]
    return cache[k]
use = df[(df.kind.isin(['tissue_raw', 'tissue_transformed', 'patient_or_DOK']) & df.capped) | df.kind.isin(['cultured_ref', 'cultured_ref_A6']) & ~df.capped]
# cap A6 reference at 8 draws/drug to keep the pair count bounded
use = pd.concat([use[use.kind != 'cultured_ref_A6'], use[use.kind == 'cultured_ref_A6'].groupby('drug').head(8)])
pairs = []
for (i, a), (j, b) in itertools.combinations(use.iterrows(), 2):
    same_base = a.baseline == b.baseline and a.src == b.src
    same_tissue = a.tissue == b.tissue
    ref = a.kind.startswith('cultured_ref') and b.kind.startswith('cultured_ref')
    if not (same_base or (same_tissue and a.src == b.src) or ref or (a.kind == 'tissue_raw' and b.kind == 'tissue_raw')): continue
    for n in NS:
        ra, rb = resid(i, n), resid(j, n)
        pairs.append(dict(i=i, j=j, kind_a=a.kind, kind_b=b.kind, src=a.src if a.src == b.src else 'mixed', base_a=a.baseline, base_b=b.baseline,
                          same_base=same_base, same_drug=a.drug == b.drug, drug_a=a.drug, drug_b=b.drug, N=n,
                          jaccard_signed=jacc(signed_set(a.text, n), signed_set(b.text, n)),
                          resid_pearson=np.corrcoef(ra, rb)[0, 1] if ra.any() and rb.any() else np.nan))
P = pd.DataFrame(pairs); P.to_csv('tables/tissue_pairwise.csv', index=False)

# ---- prior comparison: emitted signs vs sign(MDG), and emission-score correlation with MDG
prow = []
for i, r in use.iterrows():
    for n in NS:
        fm = first_mention(r.text, n)
        if not fm: continue
        idx = [GIDX[g] for g in fm]; sg = np.array(list(fm.values()))
        nz = MDG[idx] != 0
        prow.append(dict(idx=i, kind=r.kind, baseline=r.baseline, drug=r.drug, N=n, n_unique=len(fm),
                         sign_agree_MDG=float(np.mean(np.sign(MDG[idx][nz]) == sg[nz])) if nz.any() else np.nan,
                         frac_in_MDG_top500=float(np.mean(np.isin(idx, np.argsort(-np.abs(MDG))[:500])))))
pd.DataFrame(prow).to_csv('tables/tissue_prior.csv', index=False)
df.drop(columns=['text']).to_csv('tables/tissue_draw_index.csv')
print('done', len(deg), len(P), len(prow))
