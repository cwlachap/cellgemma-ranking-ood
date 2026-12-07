"""Amendment 12 (CGP-21): recompute the Hugging Face transformers termination spot-check from the raw records.

Input : hf_transformers_check/results.jsonl (one line per draw; written by hf_transformers_check/run_hf_check.py on AUICope)
        paper/data/master_draws.csv (llama.cpp Q8_0 E1 draws, for the same Sources and drug)
Output: paper/data/a12_summary.json; printed table. No model or GPU needed.
Applies the pre-registered A12.4 bar (two_arm/PROTOCOL.md) mechanically.
"""
import json, statistics as st
import pandas as pd
from common import ROOT, PAPER, wilson, fisher

STOP = ('<turn|>', '<eos>')
R = [json.loads(l) for l in (ROOT / 'hf_transformers_check' / 'results.jsonl').read_text(encoding='utf-8').splitlines() if l.strip()]
out = {'n_draws': len(R), 'sources': {}}
for src in sorted({r['source'] for r in R}):
    rs = sorted([r for r in R if r['source'] == src], key=lambda r: r['draw'])
    # re-derive the classification from ids and raw text, independent of the stored label
    def cls(r):
        ids = r['n_stop_ids_in_output']; raw = r['raw_with_special']
        if r['stop_token_id'] in (1, 106) and sum(ids.values()) == 1 and raw.endswith(STOP):
            return 'eos'
        if any(v > 0 for v in ids.values()) or any(s in raw for s in STOP):
            return 'harness_missed_stop'
        return 'limit' if r['n_generated'] >= 8192 else 'other'
    c = [cls(r) for r in rs]
    assert c == [r['stop'] for r in rs], (src, c)
    cap = [r for r, k in zip(rs, c) if k == 'limit']; eos = [r for r, k in zip(rs, c) if k == 'eos']
    lo, hi = wilson(len(eos), len(rs))
    out['sources'][src] = dict(
        baseline=rs[0]['baseline'], prompt_sha=rs[0]['prompt_sha'], n=len(rs), eos=len(eos), limit=len(cap),
        harness_missed_stop=c.count('harness_missed_stop'), other=c.count('other'), eos_wilson95=[round(lo, 3), round(hi, 3)],
        eos_stop_ids=sorted({r['stop_token_id'] for r in eos}), tokens_min=min(r['n_generated'] for r in rs), tokens_max=max(r['n_generated'] for r in rs),
        eos_tokens=sorted(r['n_generated'] for r in eos), eos_signed=sorted(r['signed'] for r in eos),
        capped_median_signed=st.median(r['signed'] for r in cap) if cap else None,
        capped_median_unique=st.median(r['unique_genes'] for r in cap) if cap else None,
        capped_median_dup_gene=st.median(r['dup_gene'] for r in cap) if cap else None,
        capped_dup_gene_range=[min(r['dup_gene'] for r in cap), max(r['dup_gene'] for r in cap)] if cap else None,
        median_tok_per_s=st.median(r['tok_per_s'] for r in rs), seeds=[r['seed'] for r in rs])

# llama.cpp Q8_0 E1 comparison, same baselines and drug
md = pd.read_csv(PAPER / 'data' / 'master_draws.csv')
e1 = md[(md.experiment.isin(['E1_oral_identity', 'D3_calibrated_sw900'])) & (md.drug == 'Rapamycin')]  # D3 holds the calibrated SW 900 Source
cmp = {}
for src, v in out['sources'].items():
    g = e1[e1.baseline == v['baseline']]
    if len(g) == 0:
        continue
    gc = g[g.stop_type == 'limit']
    cmp[src] = dict(llama_n=int(len(g)), llama_eos=int(g.eos.sum()),
                    llama_capped_median_unique=float(gc.unique_genes.median()) if len(gc) else None,
                    llama_capped_median_dup_gene=float(gc.dup_gene.median()) if len(gc) else None,
                    llama_capped_dup_gene_range=[int(gc.dup_gene.min()), int(gc.dup_gene.max())] if len(gc) else None)
out['llama_cpp_Q8_rapamycin_same_prompts_E1_D3'] = cmp

S = out['sources']
tis = [k for k in S if k.startswith('a')]; ctl = [k for k in S if k[0] in 'bc']
nt = sum(S[k]['n'] for k in tis); et = sum(S[k]['eos'] for k in tis)
missed = sum(S[k]['harness_missed_stop'] for k in S)
per = S[ctl[0]]['n']
need = {10: 7, 5: 4, 3: 3}[per]
valid = all(S[k]['eos'] >= need for k in ctl) and missed == 0
bars = {20: (6, 0), 10: (3, 0), 6: (2, 0)}
hi_bar, _ = bars[nt]
verdict = ('INVALID (harness suspect)' if not valid else
           'runtime-dependent (retitle to serving path)' if et >= hi_bar else
           'reproduces in the reference implementation' if et == 0 else 'partial (report as such; no retitle)')
out['bar'] = dict(validity_rule=f'each control >= {need}/{per} EOS and no harness_missed_stop', validity_pass=valid,
                  tissue_eos=et, tissue_n=nt, runtime_dependent_if_ge=hi_bar, reproduces_if_eq=0, verdict=verdict,
                  tissue_eos_wilson95=[round(x, 3) for x in wilson(et, nt)],
                  fisher_tissue_vs_controls=fisher(et, nt, sum(S[k]['eos'] for k in ctl), sum(S[k]['n'] for k in ctl)))
(PAPER / 'data' / 'a12_summary.json').write_text(json.dumps(out, indent=1), encoding='utf-8')
for k, v in S.items():
    print(f"{k:34s} EOS {v['eos']}/{v['n']}  limit {v['limit']}  missed {v['harness_missed_stop']}  tokens {v['tokens_min']}-{v['tokens_max']}  "
          f"capped median unique {v['capped_median_unique']} dup {v['capped_median_dup_gene']}")
print('llama.cpp Q8_0 (E1/D3) Rapamycin:', json.dumps(cmp))
print('BAR:', json.dumps(out['bar']))
