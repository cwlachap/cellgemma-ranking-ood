"""PRIMARY ARM: accuracy vs truncation length for capped draws on ground-truth-bearing cultured lines.
Outputs tables/truth_single_draw.csv (one row per draw x N) and tables/truth_pooled.csv (pooled-draw scores)."""
import numpy as np, pandas as pd
from multiprocessing import Pool
from lib import *

TR_SW = np.load(R + 'exact_truth/exact_truth_vectors.npz', allow_pickle=True)
TR_HS = np.load(R + 'exact_truth_hs766t/exact_truth_vectors_hs766t.npz', allow_pickle=True)
C_SW_UNC = ctrl_vec(R + 'two_arm/baselines/control_anchor_SW_900.json')
C_SW_TAH = ctrl_vec(R + 'two_arm/baselines/control_anchor_SW_900_tahoe.json')
C_HS = ctrl_vec(R + 'baselines_v2/control_Hs_766T_tahoe_k20_v2.json')
DRUGS = sorted(k.split('__', 1)[1] for k in TR_SW.files if k.startswith('kmeans__'))
TRUTH = {'SW': {d: np.asarray(TR_SW['kmeans__' + d], float) for d in DRUGS},
         'HS': {d: np.asarray(TR_HS['kmeans__' + d], float) for d in DRUGS}}
CTRL = {'unc_own': C_SW_UNC, 'unc_tahoectrl': C_SW_TAH, 'tahoe': C_SW_TAH, 'hs': C_HS}

def draws():
    out = []
    for r in load_jsonl(R + 'two_arm/results/sw900_truth/completions.jsonl'):
        if r['baseline'] == 'anchor_SW_900':
            for cn in ('unc_own', 'unc_tahoectrl'):
                out.append(dict(set='SW900_uncorrected', ctrlname=cn, line='SW', drug=r['pert_id'], draw=r['draw'], capped=r['stop_type'] != 'eos', text=r['content']))
    for r in load_jsonl(R + 'a6_panel/completions_a6_panel.jsonl'):
        if r['baseline'] == 'anchor_SW_900_tahoe':
            out.append(dict(set='SW900_tahoe_A6', ctrlname='tahoe', line='SW', drug=r['pert_id'], draw=r['draw'], capped=r['stop_type'] != 'eos', text=r['content']))
        else:
            out.append(dict(set='Hs766T_tahoe_A6', ctrlname='hs', line='HS', drug=r['pert_id'], draw=r['draw'], capped=r['stop_type'] != 'eos', text=r['content']))
    for r in load_jsonl(R + 'two_arm/results/sw900_tahoe_baseline/completions_sw900_tahoe_baseline.jsonl'):
        out.append(dict(set='SW900_tahoe_4draw', ctrlname='tahoe', line='SW', drug=r['pert_id'], draw=r['draw'], capped=r['stop_type'] != 'eos', text=r['content']))
    return out

def one(d):
    ctrl = CTRL[d['ctrlname']]; T = TRUTH[d['line']]; t = T[d['drug']]
    nw = len(signed_words(d['text'])); rows = []
    for n in NGRID + ['full']:
        nn = nw if n == 'full' else n
        if n != 'full' and n > nw: continue  # beyond draw length: identical to full; skip (reported as 'full')
        txt = prefix_text(d['text'], nn)
        r, dl, _ = reconstruct_v2([txt], ctrl)
        pdel = np.corrcoef(dl, t)[0, 1]; pres = np.corrcoef(r, t - MDG)[0, 1] if np.any(r) else np.nan
        mm_d = [np.corrcoef(dl, T[o])[0, 1] for o in DRUGS if o != d['drug']]
        mm_r = [np.corrcoef(r, T[o] - MDG)[0, 1] for o in DRUGS if o != d['drug']] if np.any(r) else [np.nan]
        fm = first_mention(txt); rec, prec, npool = de_metrics(fm, t)
        rows.append(dict({k: d[k] for k in ('set', 'ctrlname', 'line', 'drug', 'draw', 'capped')}, n_words_total=nw, N=n, N_eff=nn,
                         n_unique=len(fm), pearson_delta=pdel, pearson_resid=pres, mm_pearson_delta=np.nanmean(mm_d), mm_pearson_resid=np.nanmean(mm_r),
                         recall_top100_signed=rec, sign_precision_top1000=prec, n_in_top1000=npool))
    return rows

if __name__ == '__main__':
    D = draws(); print(len(D), 'draw-records')
    with Pool(7) as p: res = p.map(one, D, chunksize=8)
    df = pd.DataFrame([x for r in res for x in r]); df.to_csv('tables/truth_single_draw.csv', index=False)
    # pooled scores (decoder residual averaged over draws, the project's standard aggregation)
    prow = []
    def pooled(label, line, ctrlname, drug, texts, n):
        t = TRUTH[line][drug]; ctrl = CTRL[ctrlname]
        tx = [prefix_text(x, n) for x in texts] if n != 'full' else texts
        r, dl, _ = reconstruct_v2(tx, ctrl)
        mm = [np.corrcoef(r, TRUTH[line][o] - MDG)[0, 1] for o in DRUGS if o != drug]
        prow.append(dict(group=label, line=line, ctrlname=ctrlname, drug=drug, k=len(texts), N=n, pearson_delta=np.corrcoef(dl, t)[0, 1],
                         pearson_resid=np.corrcoef(r, t - MDG)[0, 1], mm_pearson_resid=np.mean(mm), MDG_only=np.corrcoef(MDG, t)[0, 1]))
    for drug in DRUGS:
        U = [x for x in D if x['set'] == 'SW900_uncorrected' and x['ctrlname'] == 'unc_own' and x['drug'] == drug and x['capped']]
        A = sorted([x for x in D if x['set'] == 'SW900_tahoe_A6' and x['drug'] == drug and not x['capped']], key=lambda x: x['draw'])
        Ac = [x for x in D if x['set'] == 'SW900_tahoe_A6' and x['drug'] == drug and x['capped']]
        Hc = sorted([x for x in D if x['set'] == 'Hs766T_tahoe_A6' and x['drug'] == drug and x['capped']], key=lambda x: x['draw'])
        He = sorted([x for x in D if x['set'] == 'Hs766T_tahoe_A6' and x['drug'] == drug and not x['capped']], key=lambda x: x['draw'])
        for n in NGRID + ['full']:
            if U:
                pooled('SW900_uncorrected_capped', 'SW', 'unc_own', drug, [x['text'] for x in U], n)
                pooled('SW900_uncorrected_capped_tahoectrl', 'SW', 'unc_tahoectrl', drug, [x['text'] for x in U], n)
            if len(A) >= 4: pooled('SW900_tahoe_EOS_first4', 'SW', 'tahoe', drug, [x['text'] for x in A[:4]], n)
            if len(A) >= 8: pooled('SW900_tahoe_EOS_all', 'SW', 'tahoe', drug, [x['text'] for x in A], n)
            if len(Ac) >= 4: pooled('SW900_tahoe_capped_inpanel', 'SW', 'tahoe', drug, [x['text'] for x in Ac], n)
            if len(Hc) >= 4 and len(He) >= 4:
                k = min(len(Hc), len(He))
                pooled('Hs766T_capped_matchedk', 'HS', 'hs', drug, [x['text'] for x in Hc[:k]], n)
                pooled('Hs766T_EOS_matchedk', 'HS', 'hs', drug, [x['text'] for x in He[:k]], n)
    pd.DataFrame(prow).to_csv('tables/truth_pooled.csv', index=False)
    print('done', len(df), len(prow))
