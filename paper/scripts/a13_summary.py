"""Amendment 13 (CGP-22): recompute the Hugging Face transformers replication of the Source-construction-convention
contrast (UNCALIBRATED DepMap SW 900, Rapamycin 5.0 uM, 10 draws) from the raw per-draw records.

Input : hf_transformers_check_a13/results.jsonl, token_parity.json
        hf_transformers_check/results.jsonl (A12 controls b and c, same runtime)
        paper/data/master_draws.csv (llama.cpp Q8_0 draws: uncalibrated anchor_SW_900 and calibrated D3)
Output: paper/data/a13_summary.json and a printed table. No model or GPU needed.
Applies the pre-registered A13.4 bar (two_arm/PROTOCOL.md): 0-2/10 EOS = contrast reproduces under transformers;
>= 7/10 = runtime-dependent; 3-6/10 = partial. Validity (applied first): token-id parity holds and no harness_missed_stop.
The Fisher / Wilson / profile comparisons are descriptive and are not part of the verdict.
"""
import json, statistics as st
import pandas as pd
from common import ROOT, PAPER, wilson, fisher

STOP = ('<turn|>', '<eos>')
R = sorted([json.loads(l) for l in (ROOT / 'hf_transformers_check_a13' / 'results.jsonl').read_text(encoding='utf-8').splitlines() if l.strip()],
           key=lambda r: r['draw'])
parity = json.loads((ROOT / 'hf_transformers_check_a13' / 'token_parity.json').read_text(encoding='utf-8'))
A12 = [json.loads(l) for l in (ROOT / 'hf_transformers_check' / 'results.jsonl').read_text(encoding='utf-8').splitlines() if l.strip()]

def cls(r):  # re-derive the classification from ids and raw text, independent of the stored label (same rule as a12_summary.py)
    ids = r['n_stop_ids_in_output']; raw = r['raw_with_special']
    if r['stop_token_id'] in (1, 106) and sum(ids.values()) == 1 and raw.endswith(STOP):
        return 'eos'
    if any(v > 0 for v in ids.values()) or any(s in raw for s in STOP):
        return 'harness_missed_stop'
    return 'limit' if r['n_generated'] >= 8192 else 'other'

c = [cls(r) for r in R]
assert c == [r['stop'] for r in R], c
assert len({r['prompt_sha'] for r in R}) == 1 and R[0]['prompt_sha'] == '7f685de476e1511a'
assert [r['seed'] for r in R] == list(range(22016000, 22016010))
assert all(r['n_prompt_tokens'] == 4188 for r in R)
n = len(R); eos = [r for r, k in zip(R, c) if k == 'eos']; cap = [r for r, k in zip(R, c) if k == 'limit']
missed = c.count('harness_missed_stop'); other = c.count('other')
parity_ok = bool(parity['all_identical'])
valid = parity_ok and missed == 0
k_eos = len(eos)
verdict = ('INVALID (harness suspect)' if not valid else
           'runtime-dependent (contrast specific to the llama.cpp serving path)' if k_eos >= 7 else
           'reproduces under transformers' if k_eos <= 2 else 'partial (report as such; contrast not claimed as reproduced)')

# A12 controls under the same runtime
def a12(src):
    rs = [r for r in A12 if r['source'] == src]
    return sum(1 for r in rs if r['stop'] == 'eos'), len(rs)
b = a12('b_SW900_DepMap_tahoecal'); cc = a12('c_SW900_Tahoe')

# llama.cpp Q8_0
md = pd.read_csv(PAPER / 'data' / 'master_draws.csv')
unc = md[(md.baseline == 'anchor_SW_900') & (md['mode'] == 'standard') & md.drug.isin(['Celecoxib', 'Rapamycin'])]
unc_rap = unc[unc.drug == 'Rapamycin']
unc_all = md[(md.baseline == 'anchor_SW_900') & (md['mode'] == 'standard')]
d3 = md[md.experiment == 'D3_calibrated_sw900']
k = lambda df: (int(df.eos.sum()), int(len(df)))
cap_l = unc_rap[unc_rap.stop_type == 'limit']
cap_l_all = unc[unc.stop_type == 'limit']

out = dict(
    n_draws=n, source='anchor_SW_900 (uncalibrated DepMap 24Q2 SW 900)', drug='Rapamycin 5.0 uM', prompt_sha=R[0]['prompt_sha'],
    n_prompt_tokens=R[0]['n_prompt_tokens'], seeds=[r['seed'] for r in R],
    eos=k_eos, limit=len(cap), harness_missed_stop=missed, other=other, eos_wilson95=[round(float(x), 3) for x in wilson(k_eos, n)],
    eos_draws=[dict(draw=r['draw'], seed=r['seed'], tokens=r['n_generated'], stop_token_id=r['stop_token_id'], signed=r['signed'],
                    unique=r['unique_genes'], dup=r['dup_gene']) for r in eos],
    capped_tokens=sorted({r['n_generated'] for r in cap}), capped_n_stop_ids=sum(sum(r['n_stop_ids_in_output'].values()) for r in cap),
    capped_unique_range=[min(r['unique_genes'] for r in cap), max(r['unique_genes'] for r in cap)],
    capped_dup_range=[min(r['dup_gene'] for r in cap), max(r['dup_gene'] for r in cap)],
    capped_median_unique=st.median(r['unique_genes'] for r in cap), capped_median_dup=st.median(r['dup_gene'] for r in cap),
    capped_signed_range=[min(r['signed'] for r in cap), max(r['signed'] for r in cap)],
    median_tok_per_s=st.median(r['tok_per_s'] for r in R), wall_s_total=round(sum(r['wall_s'] for r in R), 1),
    parity_all_identical=parity_ok, parity_n_tokens=int(parity['prompts'][0]['n_hf']),
    bar=dict(rule='0-2/10 reproduces; 3-6/10 partial; >= 7/10 runtime-dependent; validity: parity and no harness_missed_stop',
             validity_pass=valid, verdict=verdict),
    A12_controls_same_runtime=dict(b_calibrated_DepMap_SW900=list(b), c_Tahoe_SW900=list(cc)),
    llama_Q8_0=dict(uncal_celecoxib_rapamycin=k(unc), uncal_rapamycin=k(unc_rap), uncal_14_drug_panel=k(unc_all), calibrated_D3=k(d3),
                    uncal_capped_rapamycin_median_unique=float(cap_l.unique_genes.median()), uncal_capped_rapamycin_median_dup=float(cap_l.dup_gene.median()),
                    uncal_capped_rapamycin_unique_range=[int(cap_l.unique_genes.min()), int(cap_l.unique_genes.max())],
                    uncal_capped_rapamycin_dup_range=[int(cap_l.dup_gene.min()), int(cap_l.dup_gene.max())],
                    uncal_capped_cel_rap_median_unique=float(cap_l_all.unique_genes.median()), uncal_capped_cel_rap_median_dup=float(cap_l_all.dup_gene.median()),
                    uncal_capped_cel_rap_unique_range=[int(cap_l_all.unique_genes.min()), int(cap_l_all.unique_genes.max())],
                    uncal_capped_cel_rap_dup_range=[int(cap_l_all.dup_gene.min()), int(cap_l_all.dup_gene.max())]),
    fisher_two_sided=dict(
        A13_vs_A12_b_calibrated_transformers=fisher(k_eos, n, *b),
        A13_vs_A12_b_plus_c_transformers=fisher(k_eos, n, b[0] + cc[0], b[1] + cc[1]),
        A13_vs_llama_uncal_rapamycin_0of4=fisher(k_eos, n, *k(unc_rap)),
        A13_vs_llama_uncal_cel_rap_0of8=fisher(k_eos, n, *k(unc)),
        llama_uncal_0of8_vs_calibrated_D3=fisher(*k(unc), *k(d3)),
        pre_stated_0of10_vs_10of10=fisher(0, 10, 10, 10)),
    note='Verdict is the pre-registered A13.4 bar only. Fisher, Wilson and profile comparisons are descriptive; one Source, one drug.')
(PAPER / 'data' / 'a13_summary.json').write_text(json.dumps(out, indent=1), encoding='utf-8')
for r, kk in zip(R, c):
    print(f"draw {r['draw']} seed {r['seed']} {kk:6s} tokens {r['n_generated']:5d} last_id {r['stop_token_id']} signed {r['signed']} unique {r['unique_genes']} dup {r['dup_gene']}")
print('A13 EOS', f'{k_eos}/{n}', 'limit', len(cap), 'missed', missed, 'other', other, 'Wilson95', out['eos_wilson95'])
print('capped unique range', out['capped_unique_range'], 'dup range', out['capped_dup_range'], 'median', out['capped_median_unique'], out['capped_median_dup'])
print('A12 controls (same runtime): b', b, 'c', cc)
print('llama.cpp:', json.dumps(out['llama_Q8_0']))
print('Fisher:', json.dumps(out['fisher_two_sided']))
print('BAR:', json.dumps(out['bar']))
