#!/usr/bin/env python3
"""Build one de-duplicated per-draw table from the raw completion files used in the paper.

Every row = one generation. Metrics are recomputed from the raw `content` string:
  tokens       = tokens_predicted reported by llama-server
  signed       = number of whitespace tokens starting with '+' or '-' (len>1)
  unique_genes = number of distinct gene symbols among signed tokens (sign stripped)
  dup_gene     = signed - unique_genes   (repeat mentions of an already-emitted gene, either sign)
  dup_signed   = signed - number of distinct signed tokens (exact '+GENE'/'-GENE' repeats)
  eos          = stop_type == 'eos'
Exact duplicates (same file-independent key: baseline, pert, concentration, seed, sha1(content)) are dropped;
some completion files on the box are copies of each other (e.g. dok_fix/diag/*_pc_1748.jsonl, two_arm smoke2).
Read-only on all inputs. Output: paper/data/master_draws.csv
"""
import json, hashlib
from pathlib import Path
import pandas as pd

R = Path(__file__).resolve().parents[2]  # repo root
FILES = {  # file -> experiment label
    'oral_identity_test/completions_oral_identity.jsonl': 'E1_oral_identity',
    'ribo_depletion_test/completions_ribo_depletion.jsonl': 'E3_ribo_depletion',
    'tissue_culture_transform/completions_tissue_culture.jsonl': 'E4_transform',
    'two_arm/results/sw900_truth/completions.jsonl': 'E0_two_arm',
    'two_arm/results/smoke2/completions.jsonl': 'E0_two_arm',
    'two_arm/results/sw900_tahoe_baseline/completions_sw900_tahoe_baseline.jsonl': 'E0_sw900_tahoe',
    'dok_readiness/prelim_run/completions_dok_prelim.jsonl': 'E2_dok_prelim',
    'dok_fix/diag/completions_diag.jsonl': 'E2_dok_diag',
    'dok_fix/diag/completions_diag_pc_1748.jsonl': 'E2_dok_diag',
    'dok_fix/diag/completions_sampling_exploratory_pc_1751.jsonl': 'E2_dok_sampling',
    'dok_fix/prelim_hybrid/completions_dok_prelim.jsonl': 'E2_dok_hybrid',
    'dok_fix/round2/completions_round2_exploratory.jsonl': 'E2_dok_round2',
    'a6_panel/completions_a6_panel.jsonl': 'E5_a6_panel',
    'bicr6/completions_bicr6_fullplate.jsonl': 'E6_bicr6_fullplate',
    'bicr6/completions_bicr6_rdkit.jsonl': 'E6_bicr6_primary10',
    'reproduction_check/reproduction_completions.jsonl': 'E7_card_example',
    'dok_fix/d3_calibrated/completions_D3.jsonl': 'D3_calibrated_sw900',
}

def metrics(content):
    toks = content.split()
    sg = [t for t in toks if t[:1] in '+-' and len(t) > 1]
    genes = [t[1:] for t in sg]
    return len(sg), len(set(genes)), len(sg) - len(set(genes)), len(sg) - len(set(sg))

rows, seen, ndup = [], set(), 0
for rel, exp in FILES.items():
    p = R / rel
    if not p.exists():
        print('MISSING', rel); continue
    for line in p.read_text(encoding='utf-8').splitlines():
        if not line.strip(): continue
        r = json.loads(line)
        content = r.get('content', '')
        if 'baseline' in r:
            bl, pert, conc = r['baseline'], r.get('pert_id'), r.get('concentration')
        else:  # reproduction_check rows
            if r.get('task') != 'card_example':
                bl, pert, conc = 'repro_' + str(r.get('task')), r.get('label'), None
            else:
                bl, pert, conc = 'card_example_A549_tahoe_cell0', 'Panobinostat', '0.5 uM'
        key = (bl, pert, conc, r.get('seed'), hashlib.sha1(content.encode()).hexdigest())
        if key in seen:
            ndup += 1; continue
        seen.add(key)
        signed, uniq, dupg, dups = metrics(content)
        tag = str(r.get('tag') or '')
        # protocol mode: 'standard' = sampled T0.7/top_k64/top_p0.95, n_predict 8192. Others are labelled and excluded
        # from rate calculations (round2 'topdeg1024' used n_predict 1024; 'greedyT0' used T=0; card-example greedy run).
        mode = 'standard'
        if tag == 'topdeg1024': mode = 'npredict1024'
        elif tag == 'greedyT0' or r.get('greedy'): mode = 'greedy'
        elif exp == 'E2_dok_sampling': mode = 'alt_sampler'
        rows.append(dict(experiment=exp, mode=mode, tag=tag, file=rel, baseline=bl, drug=pert, concentration=conc, draw=r.get('draw'),
                         seed=r.get('seed'), greedy=r.get('greedy', False), stop_type=r.get('stop_type'),
                         eos=r.get('stop_type') == 'eos', tokens=r.get('tokens_predicted'),
                         signed=signed, unique_genes=uniq, dup_gene=dupg, dup_signed=dups))
df = pd.DataFrame(rows)
out = R / 'paper/data/master_draws.csv'
df.to_csv(out, index=False)
print(f'{len(df)} unique draws written to {out}; {ndup} exact duplicate rows dropped')
print(df.groupby(['experiment', 'baseline']).agg(n=('eos', 'size'), eos=('eos', 'sum')).to_string())
