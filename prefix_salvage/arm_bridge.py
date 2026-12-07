"""BRIDGE: puts tissue capped draws and truth-bearing capped draws on the same structural axes
(degeneracy onset, prompt echo, MDG-sign agreement, drug identification against the cultured SW 900 consensus),
so the accuracy curve from the truth arm can be judged for how well it transfers to tissue."""
import glob, numpy as np, pandas as pd
from collections import defaultdict
from lib import *

# prompt lists by prompt_sha
PL = {}
for f in glob.glob(R + '*/prompts*.jsonl') + glob.glob(R + '*/*/prompts*.jsonl'):
    for r in load_jsonl(f):
        p = r['prompt']
        try:
            src = p.split('\nSource:')[1].split('\n')[0].split(); mg = p.split('\nMean Global prediction:')[1].split('\n')[0].split()
        except IndexError:
            continue
        PL[r['prompt_sha']] = (set(g.upper() for g in src), set(g.upper() for g in mg))

D = []
def add(src, f, kindfn):
    for r in load_jsonl(R + f):
        k = kindfn(r)
        if k: D.append(dict(src=src, kind=k, baseline=r['baseline'], drug=r['pert_id'], draw=r['draw'], capped=r['stop_type'] != 'eos', sha=r.get('prompt_sha'), text=r['content']))
add('two_arm', 'two_arm/results/sw900_truth/completions.jsonl', lambda r: 'SW900_uncorrected' if r['baseline'] == 'anchor_SW_900' else ('patient_or_DOK' if 'H596' not in r['baseline'] else None))
add('a6', 'a6_panel/completions_a6_panel.jsonl', lambda r: 'SW900_tahoe_A6' if r['baseline'] == 'anchor_SW_900_tahoe' else 'Hs766T_A6')
add('oral', 'oral_identity_test/completions_oral_identity.jsonl', lambda r: None if 'SW900' in r['baseline'] else 'tissue_raw')
add('ribo', 'ribo_depletion_test/completions_ribo_depletion.jsonl', lambda r: None if 'SW_900' in r['baseline'] else 'tissue_transformed')
add('tct', 'tissue_culture_transform/completions_tissue_culture.jsonl', lambda r: None if 'SW900' in r['baseline'] or 'SW_900' in r['baseline'] else 'tissue_transformed')
df = pd.DataFrame(D); print(df.groupby(['kind', 'capped']).size()); print('missing prompt lists:', df.sha.map(lambda s: s not in PL).sum())

# SW 900 cultured consensus per drug (A6 EOS draws): gene->sign emitted in >=25% of draws (first 300 words)
A6 = df[(df.kind == 'SW900_tahoe_A6') & ~df.capped]
DRUGS = sorted(A6.drug.unique())
def consensus(rows):
    cnt = defaultdict(int); n = len(rows)
    for t in rows.text:
        for g, s in first_mention(t, 300).items(): cnt[(g, s)] += 1
    return {k for k, v in cnt.items() if v >= 0.25 * n}
CONS = {d: consensus(A6[A6.drug == d]) for d in DRUGS}
CONS_LOO = {}  # leave-one-out for A6 EOS draws themselves
NS = [50, 100, 200, 300, 500, 800]
rows = []
for i, r in df.iterrows():
    dup, cum = degeneracy_profile(r.text)
    base = dict(i=i, kind=r.kind, baseline=r.baseline, drug=r.drug, draw=r.draw, capped=r.capped, n_words=len(dup),
                onset80=onset(dup, 50, 0.8), onset50=onset(dup, 50, 0.5))
    srcset, mgset = PL.get(r.sha, (set(), set()))
    cons = CONS
    if r.kind == 'SW900_tahoe_A6' and not r.capped:
        cons = dict(CONS); cons[r.drug] = consensus(A6[(A6.drug == r.drug) & (A6.draw != r.draw)])
    for n in NS:
        fm = first_mention(r.text, n)
        if not fm: continue
        gs = list(fm); idx = [GIDX[g] for g in gs]; sg = np.array([fm[g] for g in gs]); nz = MDG[idx] != 0
        pre = set(fm.items()); opp = {(g, -s) for g, s in fm.items()}
        sc = {d: (len(pre & cons[d]) - len(opp & cons[d])) / len(pre) for d in DRUGS}
        ranked = sorted(DRUGS, key=lambda d: -sc[d])
        rows.append(dict(base, N=n, n_unique=len(fm), echo_source=np.mean([g in srcset for g in gs]) if srcset else np.nan,
                         echo_meanglobal=np.mean([g in mgset for g in gs]) if mgset else np.nan,
                         sign_agree_MDG=float(np.mean(np.sign(MDG[idx][nz]) == sg[nz])) if nz.any() else np.nan,
                         true_drug_rank14=ranked.index(r.drug) + 1, cel_vs_rap_correct=(sc['Celecoxib'] > sc['Rapamycin']) == (r.drug == 'Celecoxib') if r.drug in ('Celecoxib', 'Rapamycin') else np.nan,
                         score_true=sc[r.drug], other_tissue_drug_rank14=(ranked.index('Rapamycin' if r.drug=='Celecoxib' else 'Celecoxib')+1) if r.drug in ('Celecoxib','Rapamycin') else np.nan, score_other_mean=np.mean([sc[d] for d in DRUGS if d != r.drug])))
out = pd.DataFrame(rows); out.to_csv('tables/bridge_per_draw.csv', index=False)
print('done', len(out))
