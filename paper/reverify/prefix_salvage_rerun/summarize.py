"""Builds the summary tables and statistics quoted in REPORT.md from tables/*.csv (plus raw completions for degeneracy curves)."""
import json, numpy as np, pandas as pd
from scipy.stats import wilcoxon, binomtest
from lib import *
rng = np.random.default_rng(0)
NG = NGRID
S = {}
def boot_med(x, B=5000):
    x = np.asarray(x); x = x[~np.isnan(x)]
    m = [np.median(rng.choice(x, len(x))) for _ in range(B)]; return float(np.median(x)), float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))

# ---------- PRIMARY: pooled SW900-uncorrected capped vs clean ceiling, per drug ----------
p = pd.read_csv('tables/truth_pooled.csv'); p['Nk'] = p.N.astype(str)
p['margin'] = p.pearson_resid - p.mm_pearson_resid
ceil = p[(p.group == 'SW900_tahoe_EOS_first4') & (p.Nk == 'full')].set_index('drug')
ceil32 = p[(p.group == 'SW900_tahoe_EOS_all') & (p.Nk == 'full')].set_index('drug')
rows = []
for grp in ['SW900_uncorrected_capped', 'SW900_uncorrected_capped_tahoectrl', 'SW900_tahoe_EOS_first4']:
    for n in [str(x) for x in NG] + ['full']:
        x = p[(p.group == grp) & (p.Nk == n)].set_index('drug').loc[ceil.index]
        r = dict(group=grp, N=n, n_drugs=len(x))
        for m in ['pearson_delta', 'pearson_resid', 'margin']:
            r[m + '_med'] = x[m].median()
            dif = x[m] - ceil[m]; r[m + '_minus_ceiling_med'] = dif.median()
            r[m + '_wilcoxon_p_vs_ceiling'] = wilcoxon(dif).pvalue if (dif != 0).any() else np.nan
        r['delta_minus_MDG_med'] = (x.pearson_delta - x.MDG_only).median()
        r['delta_minus_MDG_wilcoxon_p'] = wilcoxon(x.pearson_delta - x.MDG_only).pvalue
        r['margin_wilcoxon_p_vs0'] = wilcoxon(x.margin).pvalue
        r['frac_ceiling_resid_med'] = (x.pearson_resid / ceil.pearson_resid).median()
        r['frac_ceiling_margin_med'] = (x.margin / ceil.margin).median()
        r['frac_ceiling_gain_over_MDG_med'] = ((x.pearson_delta - x.MDG_only) / (ceil.pearson_delta - ceil.MDG_only)).median()
        rows.append(r)
prim = pd.DataFrame(rows); prim.to_csv('tables/primary_curve_summary.csv', index=False)
S['ceiling_first4_full'] = {m: float(ceil[m].median()) for m in ['pearson_delta', 'pearson_resid', 'margin', 'MDG_only']}
S['ceiling_32draw_full'] = {m: float(ceil32[m].median()) for m in ['pearson_delta', 'pearson_resid', 'margin']}
pu = prim[prim.group == 'SW900_uncorrected_capped'].set_index('N')
S['unc_best'] = {m: dict(N=pu[m + '_med'].astype(float).idxmax(), value=float(pu[m + '_med'].max())) for m in ['pearson_delta', 'pearson_resid', 'margin']}
# per-drug table at N=200 and full
pdrug = []
for n in ['100', '200', '300', 'full']:
    x = p[(p.group == 'SW900_uncorrected_capped') & (p.Nk == n)].set_index('drug')
    for d in ceil.index:
        pdrug.append(dict(drug=d, N=n, unc_delta=x.loc[d, 'pearson_delta'], unc_resid=x.loc[d, 'pearson_resid'], unc_margin=x.loc[d, 'margin'],
                          clean4_delta=ceil.loc[d, 'pearson_delta'], clean4_resid=ceil.loc[d, 'pearson_resid'], clean4_margin=ceil.loc[d, 'margin'], MDG_only=ceil.loc[d, 'MDG_only']))
pd.DataFrame(pdrug).to_csv('tables/primary_per_drug.csv', index=False)

# ---------- Hs766T matched-k capped vs EOS; SW900 in-panel ----------
hrow = []
for n in [str(x) for x in NG] + ['full']:
    c = p[(p.group == 'Hs766T_capped_matchedk') & (p.Nk == n)].set_index('drug'); e = p[(p.group == 'Hs766T_EOS_matchedk') & (p.Nk == n)].set_index('drug').loc[c.index]
    efull = p[(p.group == 'Hs766T_EOS_matchedk') & (p.Nk == 'full')].set_index('drug').loc[c.index]
    r = dict(N=n, n_drugs=len(c))
    for m in ['pearson_delta', 'pearson_resid', 'margin']:
        r[f'capped_{m}'] = c[m].median(); r[f'EOS_sameN_{m}'] = e[m].median(); r[f'EOS_full_{m}'] = efull[m].median()
        r[f'capped_minus_EOSfull_{m}_p'] = wilcoxon(c[m] - efull[m]).pvalue
    r['MDG_only'] = c.MDG_only.median(); hrow.append(r)
pd.DataFrame(hrow).to_csv('tables/hs766t_matched_summary.csv', index=False)

sd = pd.read_csv('tables/truth_single_draw.csv'); sd['Nk'] = sd.N.astype(str)
sd['margin'] = sd.pearson_resid - sd.mm_pearson_resid
# in-panel SW900: per drug, capped single-draw (at N) vs EOS single-draw full-length
ip = []
a6 = sd[sd.set == 'SW900_tahoe_A6']
for d in sorted(a6[a6.capped].drug.unique()):
    e = a6[(a6.drug == d) & ~a6.capped & (a6.Nk == 'full')]
    for n in [str(x) for x in NG] + ['full']:
        c = a6[(a6.drug == d) & a6.capped & (a6.Nk == n)]
        if len(c): ip.append(dict(drug=d, N=n, n_capped=len(c), n_eos=len(e), capped_delta=c.pearson_delta.mean(), eos_delta=e.pearson_delta.mean(),
                                   capped_resid=c.pearson_resid.mean(), eos_resid=e.pearson_resid.mean(), capped_margin=c.margin.mean(), eos_margin=e.margin.mean()))
pd.DataFrame(ip).to_csv('tables/sw900_inpanel_capped_vs_eos.csv', index=False)

# ---------- degeneracy curves for truth-arm capped draws (to compare with tissue) ----------
curv = []
def addcurves(label, texts):
    for t in texts:
        dup, cum = degeneracy_profile(t)
        nov = 1 - pd.Series(dup.astype(float)).rolling(50, min_periods=50).mean().shift(-49).values
        curv.append(pd.DataFrame(dict(group=label, pos=np.arange(len(dup))[::10], cum_dup=cum[::10], novel_win50=nov[::10])))
U = [r['content'] for r in load_jsonl(R + 'two_arm/results/sw900_truth/completions.jsonl') if r['baseline'] == 'anchor_SW_900' and r['stop_type'] != 'eos']
H = [r['content'] for r in load_jsonl(R + 'a6_panel/completions_a6_panel.jsonl') if r['baseline'] != 'anchor_SW_900_tahoe' and r['stop_type'] != 'eos']
addcurves('SW900_uncorrected_capped', U); addcurves('Hs766T_capped', H)
tc = pd.read_csv('tables/tissue_degeneracy_curves.csv').rename(columns={'kind': 'group'}).drop(columns='idx')
tc['group'] = tc.group.replace({'tissue_raw': 'tissue_raw_capped', 'tissue_transformed': 'tissue_transformed_capped', 'patient_or_DOK': 'patient_or_DOK_capped', 'cultured_other': 'NCI-H596_uncorrected_capped'})
allc = pd.concat(curv + [tc]); allc.to_csv('tables/degeneracy_curves_all.csv', index=False)
b = pd.read_csv('tables/bridge_per_draw.csv'); b50 = b[b.N == 50]
on = b50[b50.capped].groupby('kind')[['onset80', 'onset50']].describe(percentiles=[.1, .25, .5, .75, .9]).round(0)
on.to_csv('tables/onset_distribution_by_group.csv')
S['onset_median'] = {k: dict(onset80=float(v.onset80), onset50=float(v.onset50)) for k, v in b50[b50.capped].groupby('kind')[['onset80', 'onset50']].median().iterrows()}
S['onset80_p10'] = b50[b50.capped].groupby('kind').onset80.quantile(0.1).to_dict()
S['first_dup_median_tissue_raw'] = float(pd.read_csv('tables/tissue_degeneracy_per_draw.csv').query("kind=='tissue_raw' and capped").first_dup_pos.median())

# ---------- reproducibility & drug specificity ----------
P = pd.read_csv('tables/tissue_pairwise.csv')
def cls(r):
    if r.kind_a == r.kind_b == 'cultured_ref_A6': return 'cultured_SW900_A6_EOS'
    if r.kind_a == r.kind_b == 'tissue_raw' and r.same_base: return 'tissue_raw_same_profile'
    if r.kind_a == r.kind_b == 'tissue_raw': return 'tissue_raw_cross_profile'
    if r.kind_a == r.kind_b == 'tissue_transformed' and r.same_base: return 'tissue_transformed_same_profile'
    return None
P['cls'] = P.apply(cls, axis=1); P = P[P.cls.notna()]
rep = P.groupby(['cls', 'same_drug', 'N']).agg(n_pairs=('i', 'size'), jaccard_med=('jaccard_signed', 'median'), resid_r_med=('resid_pearson', 'median')).reset_index()
rep.to_csv('tables/reproducibility_specificity.csv', index=False)
# per-profile specificity (within-drug minus between-drug), sign test across profiles, at N=200
spec = []
for c in ['tissue_raw_same_profile', 'tissue_transformed_same_profile', 'cultured_SW900_A6_EOS']:
    for n in [50, 100, 200, 300, 500]:
        x = P[(P.cls == c) & (P.N == n)]
        for base, g in x.groupby('base_a'):
            w = g[g.same_drug]; bt = g[~g.same_drug]
            if len(w) and len(bt): spec.append(dict(cls=c, N=n, profile=base, within_j=w.jaccard_signed.mean(), between_j=bt.jaccard_signed.mean(),
                                                    within_r=w.resid_pearson.mean(), between_r=bt.resid_pearson.mean()))
spec = pd.DataFrame(spec); spec['dj'] = spec.within_j - spec.between_j; spec['dr'] = spec.within_r - spec.between_r
spec.to_csv('tables/specificity_per_profile.csv', index=False)
S['specificity_sign_tests'] = {}
for (c, n), g in spec.groupby(['cls', 'N']):
    S['specificity_sign_tests'][f'{c}_N{n}'] = dict(n_profiles=len(g), n_pos_jaccard=int((g.dj > 0).sum()), median_dj=float(g.dj.median()), median_dr=float(g.dr.median()),
                                                    p_sign_jaccard=float(binomtest(int((g.dj > 0).sum()), len(g)).pvalue) if len(g) > 1 else None)

# ---------- bridge: drug identification, echo, MDG agreement ----------
br = b.copy()
br.loc[~br.drug.isin(['Celecoxib', 'Rapamycin']), 'cel_vs_rap_correct'] = np.nan
br.loc[~br.kind.isin(['tissue_raw', 'tissue_transformed', 'SW900_uncorrected', 'SW900_tahoe_A6', 'Hs766T_A6']), ['cel_vs_rap_correct', 'other_tissue_drug_rank14']] = np.nan
br.loc[~br.drug.isin(['Celecoxib', 'Rapamycin']), 'other_tissue_drug_rank14'] = np.nan
bs = br.groupby(['kind', 'capped', 'N']).agg(n_draws=('i', 'size'), echo_source_med=('echo_source', 'median'), echo_meanglobal_med=('echo_meanglobal', 'median'),
        sign_agree_MDG_med=('sign_agree_MDG', 'median'), true_drug_rank14_mean=('true_drug_rank14', 'mean'), top1_14way=('true_drug_rank14', lambda s: (s == 1).mean()),
        other_celrap_drug_rank14_mean=('other_tissue_drug_rank14', 'mean'), n_celrap=('cel_vs_rap_correct', 'count'), cel_vs_rap_acc=('cel_vs_rap_correct', 'mean')).reset_index()
bs.to_csv('tables/bridge_summary.csv', index=False)
cr = br[br.drug.isin(['Celecoxib', 'Rapamycin'])].groupby(['kind', 'capped', 'N']).true_drug_rank14.mean().rename('true_rank14_celrap_only').reset_index()
cr.to_csv('tables/bridge_celrap_only_rank.csv', index=False)
S['celrap_binom'] = {}
for k in ['tissue_raw', 'tissue_transformed', 'SW900_uncorrected']:
    for n in [100, 200, 300, 500]:
        x = br[(br.kind == k) & br.capped & (br.N == n)].cel_vs_rap_correct.dropna()
        if len(x): S['celrap_binom'][f'{k}_N{n}'] = dict(n=int(len(x)), correct=int(x.sum()), acc=float(x.mean()), p=float(binomtest(int(x.sum()), len(x), 0.5).pvalue))
json.dump(S, open('tables/summary_stats.json', 'w'), indent=1, default=str)
print(json.dumps(S, indent=1, default=str)[:6000])
