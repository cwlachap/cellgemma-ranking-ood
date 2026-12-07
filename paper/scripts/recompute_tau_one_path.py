#!/usr/bin/env python3
"""Round-5 audit, findings 1-2: recompute nearest-Tahoe-line Kendall tau for EVERY standard-protocol Source through ONE code path.
Code path = dok_fix/source_features_v2.py (the 'max_kendall' column of dok_fix/source_nearest_line_diagnostics.csv):
  reference = dok_fix/tahoe_dmso_linear1543_50lines.parquet (47 Tahoe DMSO line columns despite the file name);
  each line's reference list = its top 1,000 genes by value (value > 0), ordered;
  tau(Source, line) = Kendall tau between Source rank and line rank over the genes present in both lists (Source order);
  nearest_tau = max over the 47 lines (INCLUDING the line's own Tahoe reference).
Source gene lists are taken from the exact prompt each completion was generated from (matched by prompt sha256 recorded in the
completion JSONL). BICR6 is excluded: its Source is an L1000 Level-3 profile in the 11,923-gene L1000 space, not a Tahoe-convention
profile, so nearest-Tahoe-line tau is not commensurable.
Outputs: paper/data/tau_one_path.csv, paper/data/tau_one_path_sensitivity.json
Determinism (v0.12): prompt files are walked in sorted order and every file containing a given prompt hash is recorded; the
reported prompt_file for a Source is the lexicographically smallest repo-relative path among all prompt files that contain one of
its matched prompts (the same byte-identical Source often appears in several prompt files). Output is independent of filesystem
order and PYTHONHASHSEED."""
import json, os, hashlib, collections
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import kendalltau, spearmanr
ROOT = Path(__file__).resolve().parents[2]; PAPER = ROOT / 'paper'
Tl = pd.read_parquet(ROOT / 'dok_fix/tahoe_dmso_linear1543_50lines.parquet'); tah = list(Tl.index)
tls = {l: [tah[i] for i in np.argsort(-Tl[l].values) if Tl[l].values[i] > 0][:1000] for l in Tl.columns}
TLPOS = {l: {g: i for i, g in enumerate(t)} for l, t in tls.items()}

def split_source(pr):
    a = pr.index('\n\nSource: ') + len('\n\nSource: '); b = pr.index('\n\nMean Global prediction: ')
    return pr[a:b].split()

# index every prompt file in the tree by sha256(prompt) and any recorded prompt hash
sha2src = {}
for root, dirs, files in os.walk(ROOT):
    dirs[:] = sorted(x for x in dirs if x not in {'.venv', '.git', 'node_modules'})
    for f in sorted(files):
        if not f.endswith('.jsonl') or 'completion' in f: continue
        p = Path(root) / f
        try:
            for l in open(p):
                r = json.loads(l); pr = r.get('prompt')
                if not isinstance(pr, str) or '\n\nSource: ' not in pr: break
                src = split_source(pr)
                for h in (hashlib.sha256(pr.encode()).hexdigest(), r.get('prompt_sha'), r.get('sha256')):
                    if h:
                        sha2src.setdefault(h, (src, set()))[1].add(str(p.relative_to(ROOT)))
        except Exception:
            pass

# the model-card example prompt is stored as plain text, not JSONL
_card = (ROOT / 'reproduction_check/card_example_prompt.txt').read_text()
sha2src.setdefault(hashlib.sha256(_card.encode()).hexdigest(), (split_source(_card), set()))[1].add('reproduction_check/card_example_prompt.txt')

d = pd.read_csv(PAPER / 'data/master_draws.csv'); s = d[d['mode'] == 'standard']
need = collections.defaultdict(set)
for f in sorted(set(s.file)):
    for l in open(ROOT / f):
        r = json.loads(l); b = r.get('baseline') or r.get('label'); h = r.get('prompt_sha') or r.get('prompt_sha256')
        if h: need[b].add(h)
# master_draws labels the model-card example draws 'card_example_A549_tahoe_cell0'; their JSONL rows carry 'label'/'prompt_sha256'
need['card_example_A549_tahoe_cell0'].add(hashlib.sha256(_card.encode()).hexdigest())

def lookup(h):
    if h in sha2src: return sha2src[h]
    for k in sorted(sha2src):
        if k.startswith(h): return sha2src[k]
    return None

def nearest(src):
    pos = {g: i for i, g in enumerate(src)}; best = []
    for l, pt in TLPOS.items():
        common = [g for g in src if g in pt]
        best.append((kendalltau([pos[g] for g in common], [pt[g] for g in common])[0], l, len(common)))
    best.sort(reverse=True); return best[0], best[1]

rows = []
for b, g in s.groupby('baseline'):
    hs = need.get(b, set()); hits = [lookup(h) for h in sorted(hs)]; hits = [x for x in hits if x]
    srcs, files_by_src = {}, collections.defaultdict(set)
    for x in hits:
        k = hashlib.sha1(' '.join(x[0]).encode()).hexdigest()[:12]; srcs.setdefault(k, x); files_by_src[k] |= x[1]
    row = dict(source=b, n=len(g), eos=int(g.eos.sum()), eos_rate=float(g.eos.mean()), experiments=';'.join(sorted(set(g.experiment))),
               n_prompt_hashes=len(hs), n_distinct_sources=len(srcs), source_hash=';'.join(sorted(srcs)),
               prompt_file=';'.join(min(files_by_src[k]) for k in sorted(srcs)))
    if b == 'BICR6_l1000_level3':
        row['excluded'] = 'L1000-space Source (not Tahoe convention)'
    elif len(srcs) == 1:
        src = next(iter(srcs.values()))[0]
        (t1, l1, c1), (t2, l2, c2) = nearest(src)
        row.update(nearest_tau=round(float(t1), 3), nearest_line=l1, n_shared=c1, second_tau=round(float(t2), 3))
    else:
        row['excluded'] = 'no prompt with a Source found' if not srcs else 'multiple distinct Sources under one baseline'
    rows.append(row)
T = pd.DataFrame(rows).sort_values('source'); T.to_csv(PAPER / 'data/tau_one_path.csv', index=False)

# comparison with the stitched source_table.csv
st = pd.read_csv(PAPER / 'data/source_table.csv')
cmp = st[['source', 'nearest_tau', 'n', 'eos']].merge(T[['source', 'nearest_tau', 'n', 'eos', 'source_hash']], on='source', how='left', suffixes=('_stitched', '_onepath'))
cmp['abs_diff'] = (cmp.nearest_tau_stitched - cmp.nearest_tau_onepath).abs()
cmp.to_csv(PAPER / 'data/tau_stitched_vs_onepath.csv', index=False)

def sp(df):
    df = df.dropna(subset=['nearest_tau']); r = spearmanr(df.eos_rate, df.nearest_tau)
    return dict(n_sources=int(len(df)), n_draws=int(df.n.sum()), spearman=float(r.statistic), p=float(r.pvalue))
st2 = st.copy()
out = dict(
    stitched_table_67=sp(st2),
    onepath_same_67_sources_stitched_counts=sp(st2[['source', 'eos_rate', 'n']].merge(T[['source', 'nearest_tau']], on='source')),
    max_abs_tau_diff_stitched_vs_onepath=float(cmp.abs_diff.max()),
    n_tau_diff_gt_0p001=int((cmp.abs_diff > 0.001).sum()),
)
P = T[T.nearest_tau.notna()].copy()
out['onepath_all_tau_computable_sources_alldraws'] = sp(P)
P_noHs = P[P.source != 'Hs_766T_tahoe_k20_v2']
out['onepath_all_except_Hs766T'] = sp(P_noHs)
add = ['Hs_766T_tahoe_k20_v2']
out['stitched_67_plus_Hs766T'] = sp(pd.concat([st2[['source', 'eos_rate', 'n', 'nearest_tau']],
                                         T[T.source.isin(add)][['source', 'eos_rate', 'n', 'nearest_tau']]]))
# several baseline labels share an identical Source gene list (they differ in Mean Global block or prompt format);
# pool draws by distinct Source as a further sensitivity
H = P.groupby('source_hash').agg(n=('n', 'sum'), eos=('eos', 'sum'), nearest_tau=('nearest_tau', 'first'),
                                  labels=('source', lambda x: ';'.join(sorted(x)))).reset_index()
H['eos_rate'] = H.eos / H.n
H.to_csv(PAPER / 'data/tau_one_path_by_distinct_source.csv', index=False)
out['onepath_pooled_by_distinct_source'] = sp(H)
out['onepath_pooled_by_distinct_source_except_Hs766T'] = sp(H[~H.labels.str.contains('Hs_766T')])
# finding 3: the post hoc DOK-diagnostic-set gap (22 Sources of dok_fix/source_nearest_line_diagnostics.csv)
MAP = {'SW900_depmap_tahoecal': 'anchor_SW_900_depmap_tahoecal', 'SW900_depmap': 'anchor_SW_900', 'DOK_tahoecal': 'DOK_lenadj_corr_tahoecal',
       'SW900_tahoe': 'anchor_SW_900_tahoe', 'mix_DOKtahoecal_SW900tahoe_w0.5': 'DOK_tahoecal_SW900hybrid_w0.5'}
dk = pd.read_csv(ROOT / 'dok_fix/source_nearest_line_diagnostics.csv')
gap = []
for _, r in dk.iterrows():
    lab = MAP.get(r.baseline, r.baseline); h = T.loc[T.source == lab, 'source_hash']
    hh = h.iloc[0] if len(h) else None; g = H[H.source_hash == hh] if hh is not None else H.iloc[0:0]
    gap.append(dict(diag_baseline=r.baseline, tau=float(r.max_kendall), n_all_draws_same_source=int(g.n.sum()), eos_all_draws_same_source=int(g.eos.sum()),
                    labels=g.labels.iloc[0] if len(g) else ''))
gap = pd.DataFrame(gap).sort_values('tau'); gap.to_csv(PAPER / 'data/dok_diag_gap_check.csv', index=False)
out['dok_diag_gap'] = dict(
    below_0398_terminations=gap[(gap.tau <= 0.398) & (gap.eos_all_draws_same_source > 0)][['diag_baseline', 'tau', 'eos_all_draws_same_source', 'n_all_draws_same_source']].to_dict('records'),
    at_or_above_0426=gap[gap.tau >= 0.426][['diag_baseline', 'tau', 'eos_all_draws_same_source', 'n_all_draws_same_source']].to_dict('records'))
out['notes'] = ('Counts in onepath_* rows use ALL standard draws per baseline label across experiments; the stitched table counts only '
                'the experiment tied to each composition file. BICR6 excluded (L1000-space Source). fmt_uncond and fmt_meta_uncond have no Source block.')
json.dump(out, open(PAPER / 'data/tau_one_path_sensitivity.json', 'w'), indent=2)
pd.set_option('display.width', 250); print(T.to_string()); print(json.dumps(out, indent=2))
print(cmp[cmp.abs_diff > 0.001].to_string())
