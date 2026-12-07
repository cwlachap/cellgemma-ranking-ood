#!/usr/bin/env python3
"""Join Source-composition features (computed earlier, read-only) with termination outcomes (master_draws.csv, standard mode).
Composition files:
  oral_identity_test/source_composition.csv            (E1 originals; SW 900 row: nearest excludes self -> use self tau)
  ribo_depletion_test/variant_composition.csv          (E3 variants)
  tissue_culture_transform/variant_composition.csv     (E4 variants + SW 900 pooled / k20 single)
  dok_fix/source_nearest_line_diagnostics.csv + source_features_diagnostics_v2.csv (DOK/SW 900 DepMap/splice/mix variants)
  ribo_depletion_test/followup_composition.csv         (DOK_lenadj_corr_tahoecal ribo/MT count shares only)
nearest_tau = max Kendall tau between the Source's rank order and each of the 47 Tahoe DMSO line Sources in dok_fix/tahoe_dmso_linear1543_50lines.parquet (file name says 50; 47 lines present) on shared genes,
INCLUDING the line's own Tahoe reference (so a true Tahoe line scores high). Output: paper/data/source_table.csv
NOTE: nearest_tau is stitched from four upstream files (E1, E3, E4, dok_fix). paper/scripts/recompute_tau_one_path.py recomputes
tau for every Source from the exact prompts through the single dok_fix/source_features_v2.py code path; all 67 values agree to 3 d.p.
Inclusion: a Source appears here only if an upstream composition CSV exists for it (project history, not a scientific rule)."""
import sys; sys.path.insert(0, __import__('os').path.dirname(__file__))
from common import *
d = standard(); rows = []
def outcome(baselines, exps):
    g = d[d.baseline.isin(baselines) & d.experiment.isin(exps)]; return int(g.eos.sum()), len(g)
c1 = pd.read_csv(ROOT / 'oral_identity_test/source_composition.csv')
for _, r in c1.iterrows():
    k, n = outcome([r.profile], ['E1_oral_identity'])
    tau = r.self_tau_SW900 if r.profile == 'SW900_tahoe' else r.nearest_tau
    rows.append(dict(source=r.profile, family=('cultured' if r.profile == 'SW900_tahoe' else 'oral' if r.profile in ORAL_TISSUE else 'nonoral'),
        experiment='E1', variant='original', ribo_in_top1000=r.ribo_in_top1000, ribo_share=r.ribo_count_share, MT_share=r.MT_count_share,
        median_len_top100=r.median_len_top100, nearest_tau=tau, eos=k, n=n))
c3 = pd.read_csv(ROOT / 'ribo_depletion_test/variant_composition.csv')
for _, r in c3[c3.variant.str[:2].isin(['a_', 'b_', 'c_', 'd_'])].iterrows():
    k, n = outcome([f'{r.profile}__{r.variant}'], ['E3_ribo_depletion'])
    rows.append(dict(source=f'{r.profile}__{r.variant}', family='oral' if r.profile in ORAL_TISSUE else 'nonoral', experiment='E3', variant=r.variant,
        ribo_in_top1000=r.ribo_in_top1000, ribo_share=r.ribo_count_share, MT_share=r.MT_count_share, median_len_top100=r.median_len_top100,
        nearest_tau=r.nearest_tau, eos=k, n=n))
c4 = pd.read_csv(ROOT / 'tissue_culture_transform/variant_composition.csv')
for _, r in c4.iterrows():
    if r.variant == 'original': continue
    if r.profile == 'SW900_tahoe':
        name = 'anchor_SW_900_tahoe' if r.variant == 'reference_pooled' else 'SW900_k20single'; fam = 'cultured'
    else:
        name = f'{r.profile}__{r.variant}'; fam = 'oral' if r.profile in ORAL_TISSUE else 'nonoral'
    k, n = outcome([name], ['E4_transform'])
    rows.append(dict(source=name, family=fam, experiment='E4', variant=r.variant, ribo_in_top1000=r.ribo_in_top1000, ribo_share=r.ribo_count_share,
        MT_share=r.MT_count_share, median_len_top100=r.median_len_top100, nearest_tau=r.nearest_tau, eos=k, n=n))
nl = pd.read_csv(ROOT / 'dok_fix/source_nearest_line_diagnostics.csv'); sf = pd.read_csv(ROOT / 'dok_fix/source_features_diagnostics_v2.csv').set_index('baseline')
MAP = {'SW900_depmap_tahoecal': 'anchor_SW_900_depmap_tahoecal', 'SW900_depmap': 'anchor_SW_900', 'DOK_tahoecal': 'DOK_lenadj_corr_tahoecal'}
fu = pd.read_csv(ROOT / 'ribo_depletion_test/followup_composition.csv').set_index(['profile', 'variant'])
for _, r in nl.iterrows():
    if r.baseline == 'SW900_tahoe': continue
    name = MAP.get(r.baseline, r.baseline)
    g = d[d.baseline == name]; k, n = int(g.eos.sum()), len(g)
    fam = 'ext_cultured_SW900' if 'SW900' in r.baseline and 'DOK' not in r.baseline else ('DOK_SW900_mix' if ('mix' in r.baseline or 'splice' in r.baseline or 'sw900src' in r.baseline) else 'ext_cultured_DOK')
    rs = ms = np.nan
    if name == 'DOK_lenadj_corr_tahoecal': rs, ms = fu.loc[(name, 'original')].ribo_count_share, fu.loc[(name, 'original')].MT_count_share
    rows.append(dict(source=name, family=fam, experiment='E2', variant='dok_fix', ribo_in_top1000=sf.loc[r.baseline].ribo,
        ribo_share=rs, MT_share=ms, median_len_top100=sf.loc[r.baseline].median_len_top100, nearest_tau=r.max_kendall,
        second_tau=r.second, eos=k, n=n))
t = pd.DataFrame(rows); t['eos_rate'] = t.eos / t.n
t.to_csv(PAPER / 'data/source_table.csv', index=False); print(t.to_string())
