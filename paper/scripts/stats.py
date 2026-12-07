#!/usr/bin/env python3
"""All numbers quoted in MANUSCRIPT.md that come from generations. Output: paper/data/stats_summary.json + printed log."""
import json, sys
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
sys.path.insert(0, str(__import__('pathlib').Path(__file__).parent))
from common import *

d_all = load(); d = d_all[d_all['mode'] == 'standard'].copy(); S = {}
S['n_draws_total_unique'] = len(d_all); S['n_draws_standard'] = len(d)
def rate(sub):
    k, n = int(sub.eos.sum()), len(sub); lo, hi = wilson(k, n); return dict(eos=k, n=n, rate=round(k/n, 4) if n else None, ci95=[round(lo, 3), round(hi, 3)])

# E1 oral identity test (matched design)
e1 = d[d.experiment == 'E1_oral_identity']
sw = e1[e1.baseline == 'SW900_tahoe']; tis = e1[e1.baseline != 'SW900_tahoe']
oral = e1[e1.baseline.isin(ORAL_TISSUE)]; non = e1[e1.baseline.isin(NONORAL_TISSUE)]
S['E1'] = dict(sw900=rate(sw), tissue_all=rate(tis), oral=rate(oral), nonoral=rate(non),
    per_profile={b: rate(g) for b, g in e1.groupby('baseline')},
    fisher_sw900_vs_tissue=fisher(sw.eos.sum(), len(sw), tis.eos.sum(), len(tis)),
    fisher_oral_vs_nonoral=fisher(oral.eos.sum(), len(oral), non.eos.sum(), len(non)),
    tissue_cap_tokens_median=float(tis[~tis.eos].tokens.median()),
    tissue_cap_dup_gene_median=float(tis[~tis.eos].dup_gene.median()),
    tissue_cap_dup_gene_range=[int(tis[~tis.eos].dup_gene.min()), int(tis[~tis.eos].dup_gene.max())],
    tissue_cap_signed_median=float(tis[~tis.eos].signed.median()),
    sw900_tokens_median=float(sw.tokens.median()), sw900_signed_median=float(sw.signed.median()),
    sw900_dup_gene_median=float(sw.dup_gene.median()), sw900_dup_gene_max=int(sw.dup_gene.max()),
    tissue_eos_draws=tis[tis.eos][['baseline', 'drug', 'draw', 'tokens', 'signed', 'dup_gene']].to_dict('records'))

# E3 ribo/MT depletion (partial run)
e3 = d[d.experiment == 'E3_ribo_depletion'].copy(); e3['prof'] = e3.baseline.map(base_profile)
e3['variant'] = e3.baseline.str.split('__').str[1].fillna('control')
S['E3'] = dict(n_total=len(e3), planned=102, sw900=rate(e3[e3.baseline == 'anchor_SW_900_tahoe']),
    oral_all=rate(e3[e3.prof.isin(ORAL_TISSUE)]), skin_all=rate(e3[e3.prof == 'skin_epidermis_keratinocyte']),
    by_group_variant={f'{g}|{v}': rate(s) for (g, v), s in e3.assign(g=np.where(e3.prof.isin(ORAL_TISSUE), 'oral', np.where(e3.prof=='skin_epidermis_keratinocyte','skin','SW900'))).groupby(['g', 'variant'])},
    tissue_eos_draws=e3[e3.eos & (e3.prof != 'anchor_SW_900_tahoe')][['baseline', 'drug', 'draw', 'tokens', 'signed', 'dup_gene']].to_dict('records'))
S['E3']['fisher_oral_depleted_vs_sw900'] = fisher(S['E3']['oral_all']['eos'], S['E3']['oral_all']['n'], S['E3']['sw900']['eos'], S['E3']['sw900']['n'])
tis_e3 = e3[e3.prof != 'anchor_SW_900_tahoe']
S['E3']['tissue_all'] = rate(tis_e3)

# E4 transform test
e4 = d[d.experiment == 'E4_transform'].copy(); e4['prof'] = e4.baseline.map(base_profile)
e4['variant'] = e4.baseline.str.split('__').str[1]
tr = e4[e4.variant.notna()]
orig4 = e1[e1.baseline.isin(['TS_tongue_basal', 'TS_tongue_squamous', 'gingiva_keratinocyte_normal', 'skin_epidermis_keratinocyte'])]
S['E4'] = dict(transformed_all=rate(tr), originals_same4=rate(orig4),
    fisher_transformed_vs_orig=fisher(tr.eos.sum(), len(tr), orig4.eos.sum(), len(orig4)),
    anchors={b: rate(g) for b, g in e4[e4.variant.isna()].groupby('baseline')},
    by_variant={v: dict(**rate(g), fisher_vs_orig=fisher(g.eos.sum(), len(g), orig4.eos.sum(), len(orig4))) for v, g in tr.groupby('variant')},
    by_profile={p: rate(g) for p, g in tr.groupby('prof')},
    eos_draws=tr[tr.eos][['baseline', 'drug', 'draw', 'tokens', 'signed', 'dup_gene']].to_dict('records'),
    cap_dup_gene_range=[int(tr[~tr.eos].dup_gene.min()), int(tr[~tr.eos].dup_gene.max())])
# exploratory: rescue of oral+skin pooled across depletion (E3) and transforms (E4)
# A6 panel and BICR6: in-distribution cultured lines
a6 = d[d.experiment == 'E5_a6_panel']
S['A6'] = {b: dict(**rate(g), per_drug={k: rate(x) for k, x in g.groupby('drug')}) for b, g in a6.groupby('baseline')}
for b, g in a6.groupby('baseline'):
    cd = g[g.drug.isin(['Celecoxib', 'Rapamycin'])]; S['A6'][b]['celecoxib_rapamycin'] = rate(cd)
    S['A6'][b]['fisher_celrap_vs_E1tissue'] = fisher(cd.eos.sum(), len(cd), tis.eos.sum(), len(tis))
    S['A6'][b]['cap_dup_gene_median'] = float(g[~g.eos].dup_gene.median()) if (~g.eos).any() else None
    S['A6'][b]['eos_tokens_median'] = float(g[g.eos].tokens.median())
b6 = d[d.experiment.isin(['E6_bicr6_fullplate', 'E6_bicr6_primary10'])]
S['BICR6'] = dict(**rate(b6), n_compounds=int(b6.drug.nunique()), tokens_median=float(b6.tokens.median()),
                  dup_gene_median=float(b6.dup_gene.median()), signed_median=float(b6.signed.median()))
# preprocessing / platform axis (same line, different construction)
def rb(names, exps=None):
    s = d[d.baseline.isin(names)]
    if exps: s = s[s.experiment.isin(exps)]
    return rate(s)
S['platform'] = dict(
    SW900_tahoe_all_experiments=rb(SW900_TAHOE),
    SW900_depmap_uncorrected=rb(['anchor_SW_900']),
    SW900_depmap_tahoecal=rb(['anchor_SW_900_depmap_tahoecal']),
    NCI_H596_depmap_uncorrected=rb(['anchor_NCI-H596']),
    DOK_all_uncalibrated=rb(['DOK_lenadj', 'DOK_lenadj_corr', 'DOK_GSE224317_counts']),
    DOK_all_tahoecal_variants=rate(d[d.baseline.str.startswith('DOK') & d.baseline.str.contains('tahoecal') & ~d.baseline.str.contains('hybrid')]),
    DOK_hybrid_w05=rb(['DOK_tahoecal_SW900hybrid_w0.5']),
    DOK_hybrid_w03_04=rb(['DOK_tahoecal_SW900hybrid_w0.3', 'DOK_tahoecal_SW900hybrid_w0.35', 'DOK_tahoecal_SW900hybrid_w0.4']),
    fmt_variants=rate(d[d.baseline.str.startswith('fmt_')]),
    splice_SW900src_DOKmg=rb(['splice_SW900src_DOKmg']), splice_DOKsrc_SW900mg=rb(['splice_DOKsrc_SW900mg']),
    sw900src_plus_DOKkeratins=rb(['sw900src_plus_DOKkeratins']),
    patient_profiles=rb(PATIENT),
    card_example=rb(['card_example_A549_tahoe_cell0']),
)
# draw-level morphology: capped tissue vs capped in-distribution cultured
cult_cap = d[(d.experiment.isin(['E5_a6_panel', 'E0_sw900_tahoe'])) & ~d.eos]
tis_cap = pd.concat([tis[~tis.eos], tr[~tr.eos], tis_e3[~tis_e3.eos]])
cult_eos = d[d.baseline.isin(SW900_TAHOE + ['Hs_766T_tahoe_k20_v2']) & d.eos]
S['morphology'] = dict(
    tissue_cap=dict(n=len(tis_cap), dup_gene_median=float(tis_cap.dup_gene.median()), unique_median=float(tis_cap.unique_genes.median())),
    cultured_cap=dict(n=len(cult_cap), dup_gene_median=float(cult_cap.dup_gene.median()), unique_median=float(cult_cap.unique_genes.median())),
    cultured_eos=dict(n=len(cult_eos), tokens_median=float(cult_eos.tokens.median()), dup_gene_median=float(cult_eos.dup_gene.median()), unique_median=float(cult_eos.unique_genes.median())),
    mwu_dup_tissuecap_vs_culturedcap=float(mannwhitneyu(tis_cap.dup_gene, cult_cap.dup_gene).pvalue),
)
ns = d_all[d_all['mode'] != 'standard']
S['nonstandard_modes'] = {f'{m}|{b}': dict(n=len(g), eos=int(g.eos.sum()), dup_gene_median=float(g.dup_gene.median())) for (m, b), g in ns.groupby(['mode', 'baseline'])}
json.dump(S, open(PAPER / 'data/stats_summary.json', 'w'), indent=1, default=float)
print(json.dumps(S, indent=1, default=float))
