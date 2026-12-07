"""Amendment 12 cross-runtime context (descriptive, post hoc; not part of the pre-registered A12.4 verdict).

Compares the transformers counts (paper/data/a12_summary.json, from hf_transformers_check/results.jsonl) with llama.cpp
Q8_0 rates from paper/data/master_draws.csv and paper/data/source_table.csv. No model or GPU needed.
Output: paper/data/a12_context_stats.json and a printed summary.
"""
import json
import pandas as pd
from scipy.stats import binom
from common import PAPER, wilson, fisher

A = json.loads((PAPER / 'data' / 'a12_summary.json').read_text(encoding='utf-8'))['sources']
md = pd.read_csv(PAPER / 'data' / 'master_draws.csv')
st = pd.read_csv(PAPER / 'data' / 'source_table.csv')

hf_t_k = A['a1_tissue_TS_tongue_basal']['eos'] + A['a2_tissue_gingiva_keratinocyte']['eos']
hf_t_n = A['a1_tissue_TS_tongue_basal']['n'] + A['a2_tissue_gingiva_keratinocyte']['n']
hf_b = (A['b_SW900_DepMap_tahoecal']['eos'], A['b_SW900_DepMap_tahoecal']['n'])
hf_c = (A['c_SW900_Tahoe']['eos'], A['c_SW900_Tahoe']['n'])

e1 = md[md.experiment == 'E1_oral_identity']
TISSUE_E1 = ['TS_tongue_basal', 'TS_tongue_squamous', 'gingiva_keratinocyte_normal', 'GSE211630_normal_epi',
             'TS_lung_basal', 'TS_lung_AT2', 'skin_epidermis_keratinocyte']
e1t = e1[e1.baseline.isin(TISSUE_E1)]
e1t_rap = e1t[e1t.drug == 'Rapamycin']
e1sw = e1[e1.baseline == 'SW900_tahoe']
e1sw_rap = e1sw[e1sw.drug == 'Rapamycin']
d3 = md[md.experiment == 'D3_calibrated_sw900']
tis = st[st.family.isin(['oral', 'nonoral'])]          # the 43 E1-E4 tissue Sources and variants
pool_k, pool_n = int(tis.eos.sum()), int(tis.n.sum())
unc = md[(md.baseline == 'anchor_SW_900') & md.drug.isin(['Celecoxib', 'Rapamycin'])]

def band(p, n=20):
    return dict(rate=p, expected=n * p, P0=binom.pmf(0, n, p), P1_5=binom.cdf(5, n, p) - binom.pmf(0, n, p), P_ge6=binom.sf(5, n, p))

k = lambda df: (int(df.eos.sum()), int(len(df)))
out = dict(
    hf_tissue=[hf_t_k, hf_t_n], hf_tissue_wilson95=list(wilson(hf_t_k, hf_t_n)),
    llama_E1_tissue=k(e1t), llama_E1_tissue_rapamycin=k(e1t_rap), llama_E1_SW900=k(e1sw), llama_E1_SW900_rapamycin=k(e1sw_rap),
    llama_D3_calibrated=k(d3), llama_E1_E4_tissue_pooled=[pool_k, pool_n], llama_E1_E4_tissue_n_sources=int(len(tis)),
    llama_E1_E4_tissue_wilson95=list(wilson(pool_k, pool_n)),
    llama_uncal_DepMap_SW900_cel_rap=k(unc),
    tau_uncal=float(st.loc[st.source == 'anchor_SW_900', 'nearest_tau'].iloc[0]),
    tau_cal=float(st.loc[st.source == 'anchor_SW_900_depmap_tahoecal', 'nearest_tau'].iloc[0]),
    fisher=dict(
        hf_tissue_vs_E1_tissue=fisher(hf_t_k, hf_t_n, *k(e1t)),
        hf_tissue_vs_E1_tissue_rapamycin=fisher(hf_t_k, hf_t_n, *k(e1t_rap)),
        hf_tissue_vs_E1_E4_pooled=fisher(hf_t_k, hf_t_n, pool_k, pool_n),
        hf_c_vs_E1_SW900_rapamycin=fisher(*hf_c, *k(e1sw_rap)),
        hf_c_vs_E1_SW900=fisher(*hf_c, *k(e1sw)),
        hf_b_vs_D3=fisher(*hf_b, *k(d3)),
        hf_tissue_vs_hf_controls=fisher(hf_t_k, hf_t_n, hf_b[0] + hf_c[0], hf_b[1] + hf_c[1])),
    binomial_20_draws=dict(at_E1_tissue_rate=band(k(e1t)[0] / k(e1t)[1]), at_E1_E4_pooled_rate=band(pool_k / pool_n)),
    note='Descriptive, post hoc. The pre-registered A12.4 verdict (partial) is computed in a12_summary.py and is not changed by these numbers.')
(PAPER / 'data' / 'a12_context_stats.json').write_text(json.dumps(out, indent=1), encoding='utf-8')
print(json.dumps({kk: v for kk, v in out.items() if kk != 'note'}, indent=1))
