"""v0.2 numbers for Finding 1 (compound ranking), the prefix-salvage section and the convention audit.
Reads the scorer / analysis outputs (each independently re-run and byte-compared in paper/reverify/, see VERIFICATION.md)
and re-derives the quoted values. Writes paper/data/new_sections_stats.json."""
import json, numpy as np, pandas as pd
from scipy.stats import spearmanr
from common import ROOT, PAPER
B = ROOT / 'bicr6'; FP = B / 'fullplate/results_fullplate_119x16'; PS = ROOT / 'prefix_salvage/tables'; DA = ROOT / 'dok_convention_audit'
S = {}
# ---------- Finding 1: BICR6 full-plate ranking ----------
sm = json.load(open(FP / 'summary.json')); pc = pd.read_csv(FP / 'per_compound.csv'); oc = pd.read_csv(FP / 'oracle_cross_dose.csv')
qc = pd.read_csv(FP / 'generation_qc.csv')
r = lambda x, y: float(spearmanr(x, y).correlation)
S['bicr6'] = {
 'n_compounds': int(len(pc)),
 'primary_rho_recomputed': r(pc.rev_pred_primary, pc.rev_truth),
 'secondary_rho_recomputed': r(pc.rev_pred_residual, pc.rev_truth),
 'tertiary_rho_recomputed': r(pc.rev_pred_residual, pc.rev_truth_minus_MDG),
 'M1_rho_recomputed': r(pc.mag_resid_l2, pc.rev_truth), 'M2_rho_recomputed': r(pc.mag_pred_sd, pc.rev_truth),
 'oracle_rho_recomputed': r(oc.rev_alt, oc.rev_scored), 'oracle_n': int(len(oc)),
 'median_pearson_CG': float(pc.pearson_CellGemma.median()), 'median_pearson_MDG': float(pc.pearson_MDG.median()),
 'cg_beats_mdg': int((pc.pearson_CellGemma > pc.pearson_MDG).sum()),
 'own_truth_rank1': int((pc.own_truth_rank == 1).sum()),
 'median_cross_dose_truth_pearson_all': float(oc.pearson_scored_vs_alt.median()),
 'summary_json': {k: sm[k] for k in ['eos_rate', 'median_tokens', 'PRIMARY_MDG_plus_residual', 'SECONDARY_residual_only',
     'TERTIARY_residual_vs_truth_minus_MDG', 'magnitude_M1_resid_l2', 'magnitude_M2_pred_sd', 'paired_diff_ci', 'oracle_cross_dose', 'VERDICT']},
 'subsample_curve': sm['descriptive']['subsample_curve'], 'subsets': sm['descriptive']['subsets'],
 'qc_columns': list(qc.columns),
}
egfr = ['afatinib', 'erlotinib', 'gefitinib', 'lapatinib']
e = pc[pc.drug.str.lower().isin(egfr)]
S['bicr6']['egfr_fullplate'] = e[['drug', 'concentration', 'pearson_CellGemma', 'pearson_MDG', 'own_truth_rank']].to_dict('records')
S['bicr6']['egfr_fullplate_cg_minus_mdg'] = {d: float(a - b) for d, a, b in zip(e.drug, e.pearson_CellGemma, e.pearson_MDG)}
S['bicr6']['pearson_MDG_rank_of_gefitinib_among_119'] = int((pc.pearson_MDG > float(pc[pc.drug == 'gefitinib'].pearson_MDG.iloc[0])).sum() + 1)
S['bicr6']['cross_dose_truth'] = {d: float(oc[oc.drug == d].pearson_scored_vs_alt.iloc[0]) for d in ['afatinib', 'panobinostat', 'erlotinib', 'gefitinib']}
# 10-compound A7 arm (RDKit, 32 draws): which measured well each prediction matches best
m = pd.read_csv(B / 'results_rdkit_32/pred_vs_truth_matrix.csv', index_col=0); pdd = pd.read_csv(B / 'results_rdkit_32/per_drug.csv')
best = m.idxmax(axis=1)
S['bicr6']['a7_best_truth'] = best.to_dict(); S['bicr6']['a7_n_best_is_gefitinib'] = int((best == 'gefitinib').sum())
S['bicr6']['a7_n_best_is_gefitinib_excluding_itself'] = int(((best == 'gefitinib') & (best.index != 'gefitinib')).sum())
S['bicr6']['a7_egfr_resid_r'] = pdd.set_index('drug').loc[['afatinib', 'erlotinib', 'gefitinib'], 'pearson_residual'].to_dict()
S['bicr6']['a7_egfr_cg_minus_mdg'] = (pdd.set_index('drug').pearson_CellGemma - pdd.set_index('drug').pearson_MDG).loc[['afatinib', 'erlotinib', 'gefitinib']].to_dict()
S['bicr6']['a7_pearson_MDG_by_drug'] = pdd.set_index('drug').pearson_MDG.to_dict()
# ---------- prefix salvage ----------
pr = pd.read_csv(PS / 'primary_curve_summary.csv'); hs = pd.read_csv(PS / 'hs766t_matched_summary.csv'); pj = json.load(open(PS / 'summary_stats.json'))
u = pr[pr.group == 'SW900_uncorrected_capped'].set_index('N')
S['prefix'] = {'uncorrected_capped_by_N': {n: {c: float(u.loc[n, c]) for c in ['pearson_delta_med', 'pearson_resid_med', 'margin_med', 'margin_wilcoxon_p_vs0', 'delta_minus_MDG_med', 'delta_minus_MDG_wilcoxon_p']}
                                           for n in ['50', '100', '200', '300', '1000', 'full'] if n in u.index},
  'ceiling_first4_full': pj['ceiling_first4_full'], 'ceiling_32draw_full': pj['ceiling_32draw_full'], 'unc_best': pj['unc_best'],
  'onset80_median': {k: v['onset80'] for k, v in pj['onset_median'].items()}, 'onset80_p10': pj['onset80_p10'],
  'first_dup_median_tissue_raw': pj['first_dup_median_tissue_raw']}
h = hs.set_index('N')
S['prefix']['hs766t'] = {n: h.loc[n].to_dict() for n in ['200', 'full']}
S['prefix']['delta_minus_MDG_range_N50_1000'] = [float(u.loc[[n for n in u.index if n != 'full'], 'delta_minus_MDG_med'].min()), float(u.loc[[n for n in u.index if n != 'full'], 'delta_minus_MDG_med'].max())]
# ---------- convention audit ----------
bm = pd.read_csv(DA / 'benchmark_47_lines_loo.csv'); sb = pd.read_csv(DA / 'similarity_before_after.csv')
S['convention'] = {'n_lines': int(len(bm))}
for c in ['raw_self', 'cal_self', 'lenbug_self', 'cal_nearest_other', 'tahoe_line_vs_nearest_other_tahoe']:
    S['convention'][c] = {'median': float(bm[c].median()), 'min': float(bm[c].min()), 'max': float(bm[c].max()), 'n_ge_0.426': int((bm[c] >= 0.426).sum())}
S['convention']['dok_builds_max_kendall'] = dict(zip(sb.build, sb.max_kendall.astype(float)))
json.dump(S, open(PAPER / 'data/new_sections_stats.json', 'w'), indent=1, default=str)
b = S['bicr6']; print('primary', round(b['primary_rho_recomputed'], 3), 'secondary', round(b['secondary_rho_recomputed'], 3), 'oracle', round(b['oracle_rho_recomputed'], 3), b['oracle_n'])
print('M1', round(b['M1_rho_recomputed'], 3), 'M2', round(b['M2_rho_recomputed'], 3), 'gef MDG rank', b['pearson_MDG_rank_of_gefitinib_among_119'], 'A7 gef best', b['a7_n_best_is_gefitinib'])
print(json.dumps(S['bicr6']['egfr_fullplate_cg_minus_mdg'])); print(json.dumps(S['prefix']['uncorrected_capped_by_N'], indent=0)[:1500]); print(S['prefix']['delta_minus_MDG_range_N50_1000'])
print(json.dumps(S['convention'], indent=0)[:1500])
