#!/usr/bin/env python3
"""Analysis for the two-arm comparison. Pre-registered metrics in PROTOCOL.md.

Input : results/completions.jsonl  (from run_two_arm.py)
        inputs/progression_signature.csv (gene, direction +1/-1, weight)
        inputs/tahoe_measured/<anchor>_<drug>_<dose>.csv (gene, log2FoldChange, padj) if extracted
Output: results/analysis/*.csv
"""
import argparse, json, math, itertools, re
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr, mannwhitneyu

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
CACHE = RES / "completions.jsonl"
OUT = RES / "analysis"
EXCLUDE_MT = True  # set from CLI in main(); PROTOCOL amendment 3

def is_mt(g):
    return str(g).upper().startswith("MT-")
TAHOE = [g.upper() for g in json.loads(Path(__import__("os").environ.get("CELLGEMMA_TAHOE_MDG", "/workspace/cellgemma-screen/data/mean_delta_global.tahoe.json")).read_text())] \
    if Path(__import__("os").environ.get("CELLGEMMA_TAHOE_MDG", "/workspace/cellgemma-screen/data/mean_delta_global.tahoe.json")).exists() else None

def parse(content):
    out = []
    for tok in content.replace("\n", " ").split():
        if len(tok) > 1 and tok[0] in "+-":
            out.append((tok[1:].upper(), 1 if tok[0] == "+" else -1))
    # keep first occurrence of each gene
    seen, res = set(), []
    for g, s in out:
        if g in seen: continue
        seen.add(g); res.append((g, s))
    return res

def raw_signed_tokens(content):
    return [tok for tok in content.replace("\n", " ").split() if len(tok) > 1 and tok[0] in "+-"]

def sign_alternation_break(content, run=10):
    """Index (in signed tokens) where the +/- interleaving is lost for >= `run` consecutive tokens; None if never."""
    s = [t[0] for t in raw_signed_tokens(content)]
    r = 1
    for k in range(1, len(s)):
        r = r + 1 if s[k] == s[k - 1] else 1
        if r >= run:
            return k - run + 1
    return None

def signed_score(parsed, genes):
    """score = sign / log2(rank+1); genes not emitted -> 0."""
    sc = {g: s / math.log2(i + 2) for i, (g, s) in enumerate(parsed)}
    return pd.Series([sc.get(g, 0.0) for g in genes], index=genes)

def aggregate(draws, genes):
    return pd.concat([signed_score(p, genes) for p in draws], axis=1).mean(axis=1)

def topk_signed_overlap(a, b, k):
    A = set(a[:k]); B = set(b[:k])
    return len(A & B) / k

def reversal(score, sig):
    common = score.index.intersection(sig.index)
    if len(common) < 5: return np.nan
    # negative alignment => drug moves lesion away from progression direction; report as reversal = -corr
    return -spearmanr(score.reindex(common), sig.reindex(common)).statistic

def main():
    global CACHE, OUT, EXCLUDE_MT
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--completions", default=str(CACHE), help="completions.jsonl to analyze")
    ap.add_argument("--out", default=str(OUT), help="output folder for analysis CSVs")
    ap.add_argument("--no-exclude-mt", dest="exclude_mt", action="store_false",
                    help="keep mitochondrial (MT-) genes in scoring (default: MT- genes are excluded everywhere)")
    ap.set_defaults(exclude_mt=True)
    a = ap.parse_args()
    CACHE = Path(a.completions); OUT = Path(a.out); OUT.mkdir(parents=True, exist_ok=True)
    EXCLUDE_MT = a.exclude_mt
    rows = [json.loads(l) for l in CACHE.read_text(encoding="utf-8").splitlines() if l.strip()]
    df = pd.DataFrame(rows)
    df["parsed_raw"] = df["content"].map(parse)
    vocab = set(TAHOE) if TAHOE else {g for p in df["parsed_raw"] for g, _ in p}
    # keep only genes in the Tahoe decoder vocabulary (model card: discard tokens not in the gene list)
    df["parsed"] = df["parsed_raw"].map(lambda p: [(g, sg) for g, sg in p if g in vocab])
    df["n_genes"] = df["parsed"].map(len)
    genes = list(TAHOE) if TAHOE else sorted(vocab)
    n_mt_vocab = sum(is_mt(g) for g in genes)
    if EXCLUDE_MT:  # PROTOCOL amendment 3: MT- genes excluded from scoring for every baseline
        genes = [g for g in genes if not is_mt(g)]
        df["parsed"] = df["parsed"].map(lambda p: [(g, sg) for g, sg in p if not is_mt(g)])
    tahoe_set = set(genes)
    print(f"completions: {CACHE}  ->  out: {OUT}")
    print(f"MT- exclusion: {'ON' if EXCLUDE_MT else 'OFF'} ({n_mt_vocab} MT- genes in Tahoe vocabulary)")

    # ---- parse QC per completion ----
    qc = []
    for _, r in df.iterrows():
        toks = raw_signed_tokens(r["content"])
        gs = [t[1:].upper() for t in toks]
        cnt = {}
        for g in gs: cnt[g] = cnt.get(g, 0) + 1
        blocks, seen = [], set()
        for st in range(0, len(gs), 500):
            blk = set(gs[st:st + 500]); blocks.append(len(blk - seen)); seen |= blk
        qc.append(dict(baseline=r["baseline"], drug=r["pert_id"], dose=r["concentration"], draw=r.get("draw"),
                       stop_type=r.get("stop_type"), tokens_predicted=r.get("tokens_predicted"),
                       n_signed_tokens=len(toks), n_unique_genes=len(cnt),
                       duplicate_frac=round(1 - len(cnt) / max(1, len(toks)), 4),
                       valid_vocab_token_frac=round(sum(g in vocab for g in gs) / max(1, len(gs)), 4),
                       mt_tokens=sum(is_mt(g) for g in gs),
                       n_plus=sum(t[0] == "+" for t in toks), n_minus=sum(t[0] == "-" for t in toks),
                       sign_alternation_break_at=sign_alternation_break(r["content"]),
                       new_unique_genes_per_500_tokens=" ".join(map(str, blocks))))
    pd.DataFrame(qc).to_csv(OUT / "parse_qc.csv", index=False)
    sig = None
    sp = ROOT / "inputs" / "progression_signature.csv"
    if sp.exists():
        s = pd.read_csv(sp); sig = pd.Series(s["direction"].values * s["weight"].values, index=s["gene"].str.upper())
    groups = df.groupby(["baseline", "pert_id", "concentration"])
    agg, parsed_all = {}, {}
    for key, sub in groups:
        agg[key] = aggregate(list(sub["parsed"]), genes)
        parsed_all[key] = list(sub["parsed"])
    baselines = sorted(df["baseline"].unique())
    drugs = sorted({(p, c) for p, c in zip(df["pert_id"], df["concentration"])})

    # ---- pairwise concordance between baselines, same drug ----
    out = []
    for b1, b2 in itertools.combinations(baselines, 2):
        for d, c in drugs:
            if (b1, d, c) in agg and (b2, d, c) in agg:
                rho = spearmanr(agg[(b1, d, c)], agg[(b2, d, c)]).statistic
                ov100 = np.mean([topk_signed_overlap(x, y, 100) for x in parsed_all[(b1, d, c)] for y in parsed_all[(b2, d, c)]])
                r1 = reversal(agg[(b1, d, c)], sig) if sig is not None else np.nan
                r2 = reversal(agg[(b2, d, c)], sig) if sig is not None else np.nan
                out.append(dict(b1=b1, b2=b2, drug=d, dose=c, spearman_signed=rho, top100_signed_overlap=ov100,
                                reversal_b1=r1, reversal_b2=r2))
    conc = pd.DataFrame(out); conc.to_csv(OUT / "pairwise_concordance.csv", index=False)

    # ---- null: random drug pairing across the two baselines ----
    rng = np.random.default_rng(20261204)
    null = []
    for b1, b2 in itertools.combinations(baselines, 2):
        ds = [dc for dc in drugs if (b1, *dc) in agg and (b2, *dc) in agg]
        for _ in range(1000):
            i, j = rng.integers(len(ds)), rng.integers(len(ds))
            if i == j: continue
            null.append(dict(b1=b1, b2=b2, spearman_signed=spearmanr(agg[(b1, *ds[i])], agg[(b2, *ds[j])]).statistic))
    pd.DataFrame(null, columns=["b1", "b2", "spearman_signed"]).to_csv(OUT / "null_random_drug_pairing.csv", index=False)
    # exact null: every drug i in b1 paired with every drug j != i in b2 (all ordered pairs). With only 3 drugs
    # there are 6 pairs, so the sampled null above repeats the same few values; this one lists each pair once.
    exact = []
    for b1, b2 in itertools.combinations(baselines, 2):
        ds = [dc for dc in drugs if (b1, *dc) in agg and (b2, *dc) in agg]
        for i, dci in enumerate(ds):
            for j, dcj in enumerate(ds):
                if i == j: continue
                exact.append(dict(b1=b1, b2=b2, drug_b1=f"{dci[0]} {dci[1]}", drug_b2=f"{dcj[0]} {dcj[1]}",
                                  spearman_signed=spearmanr(agg[(b1, *dci)], agg[(b2, *dcj)]).statistic))
    exact_df = pd.DataFrame(exact, columns=["b1", "b2", "drug_b1", "drug_b2", "spearman_signed"])
    exact_df.to_csv(OUT / "null_random_drug_pairing_exact.csv", index=False)

    # ---- sampling-noise ceiling: split draws of the SAME baseline/drug into two halves ----
    # pre-registered: 20 random half-splits per condition (seed 20261204); draws[:h] vs draws[h:] kept as a reference
    ceil = []
    rngc = np.random.default_rng(20261204)
    for key, draws in parsed_all.items():
        if len(draws) < 4: continue
        h = len(draws) // 2
        idx = np.arange(len(draws))
        for rep in range(20):
            perm = rngc.permutation(idx)
            a = aggregate([draws[i] for i in perm[:h]], genes); b = aggregate([draws[i] for i in perm[h:2 * h]], genes)
            ceil.append(dict(baseline=key[0], drug=key[1], dose=key[2], split=rep,
                             spearman_split_half=spearmanr(a, b).statistic))
    pd.DataFrame(ceil, columns=["baseline", "drug", "dose", "split", "spearman_split_half"]).to_csv(
        OUT / "noise_ceiling_split_half.csv", index=False)
    if not ceil:
        print("split-half noise ceiling: not computed (needs >= 4 draws per baseline/drug)")

    # ---- anchor accuracy vs Tahoe measured DE (residualized measured LFC) ----
    mdir = ROOT / "inputs" / "tahoe_measured"
    acc = []
    if (mdir / "measured_index.csv").exists():
        idx = pd.read_csv(mdir / "measured_index.csv")
        rng2 = np.random.default_rng(20261204)
        for _, r in idx.iterrows():
            line_safe = str(r["line"]).replace(" ", "_")
            drug_safe = re.sub(r"[^A-Za-z0-9.+-]", "_", r["drug"])
            f = mdir / f"{line_safe}__{drug_safe}__{float(r['dose']):.2f}_uM.csv"
            dose = f"{float(r['dose']):.1f} uM" if float(r["dose"]) != 0.05 else "0.05 uM"
            key = (f"anchor_{line_safe}", r["drug"], dose)
            if key not in agg or not f.exists(): continue
            m = pd.read_csv(f).set_index("gene")
            m.index = m.index.astype(str).str.upper()
            m = m[~m.index.duplicated()]
            m = m[m.index.isin(tahoe_set)]  # Tahoe vocabulary; MT- excluded when EXCLUDE_MT  # restrict measured DE to CellGemma's Tahoe gene vocabulary
            pred = agg[key]
            common = pred.index.intersection(m.index)
            rho_res = spearmanr(pred.reindex(common), m.loc[common, "residual_lfc"]).statistic
            rho_raw = spearmanr(pred.reindex(common), m.loc[common, "log2FoldChange"]).statistic
            # null: same prediction vs measured residuals of the OTHER panel drugs (same line, same dose)
            nulls = []
            for _, r2 in idx[(idx["line"] == r["line"]) & (idx["dose"] == r["dose"]) & (idx["drug"] != r["drug"])].iterrows():
                f2 = mdir / f"{line_safe}__{re.sub(r'[^A-Za-z0-9.+-]', '_', r2['drug'])}__{float(r2['dose']):.2f}_uM.csv"
                if f2.exists():
                    m2 = pd.read_csv(f2).set_index("gene")
                    m2.index = m2.index.astype(str).str.upper()
                    m2 = m2[~m2.index.duplicated()]
                    m2 = m2[m2.index.isin(tahoe_set)]
                    c2 = pred.index.intersection(m2.index)
                    nulls.append(spearmanr(pred.reindex(c2), m2.loc[c2, "residual_lfc"]).statistic)
            # top-100 emitted predicted genes: sign agreement with measured residual
            agree = []
            for pdraw in parsed_all[key]:
                top = [(g, sg) for g, sg in pdraw[:100] if g in m.index]
                if top:
                    agree.append(np.mean([np.sign(m.loc[g, "residual_lfc"]) == sg for g, sg in top]))
            acc.append(dict(anchor=r["line"], drug=r["drug"], dose=dose, n_genes=len(common),
                            spearman_pred_vs_measured_residual=rho_res, spearman_pred_vs_measured_raw=rho_raw,
                            null_mean_other_drugs=float(np.nanmean(nulls)) if nulls else np.nan,
                            null_p95_other_drugs=float(np.nanpercentile(nulls, 95)) if nulls else np.nan,
                            top100_sign_agreement=float(np.mean(agree)) if agree else np.nan))
    acc_df = pd.DataFrame(acc); acc_df.to_csv(OUT / "anchor_accuracy_vs_measured.csv", index=False)

    # ---- summary across drugs ----
    summ = []
    if len(conc):
        nd = pd.read_csv(OUT / "null_random_drug_pairing.csv")
        cd = pd.read_csv(OUT / "noise_ceiling_split_half.csv")
        for (b1, b2), sub in conc.groupby(["b1", "b2"]):
            n = nd[(nd.b1 == b1) & (nd.b2 == b2)]["spearman_signed"]
            c_ = cd[cd.baseline.isin([b1, b2])]["spearman_split_half"]
            n_exact = exact_df[(exact_df.b1 == b1) & (exact_df.b2 == b2)]["spearman_signed"]
            obs = sub["spearman_signed"].median()
            rev_rho = spearmanr(sub["reversal_b1"], sub["reversal_b2"]).statistic if len(sub) > 2 else np.nan
            summ.append(dict(b1=b1, b2=b2, n_drugs=len(sub), median_spearman=obs,
                             null_p95=float(n.quantile(0.95)) if len(n) else np.nan,
                             ceiling_median=float(c_.median()) if len(c_) else np.nan,
                             ratio_to_ceiling=obs / c_.median() if len(c_) and c_.median() else np.nan,
                             median_top100_overlap=sub["top100_signed_overlap"].median(),
                             reversal_rank_spearman_across_drugs=rev_rho,
                             reversal_top3_overlap=len(set(sub.nlargest(3, "reversal_b1")["drug"] + " " + sub.nlargest(3, "reversal_b1")["dose"]) &
                                                       set(sub.nlargest(3, "reversal_b2")["drug"] + " " + sub.nlargest(3, "reversal_b2")["dose"])) / 3,
                             wilcoxon_p_vs_null=float(mannwhitneyu(sub["spearman_signed"], n, alternative="greater").pvalue) if len(n) else np.nan,
                             exact_null_n_pairs=len(n_exact),
                             exact_null_median=float(n_exact.median()) if len(n_exact) else np.nan,
                             exact_null_max=float(n_exact.max()) if len(n_exact) else np.nan,
                             mt_excluded=EXCLUDE_MT))
    pd.DataFrame(summ).to_csv(OUT / "concordance_summary.csv", index=False)

    # ---- reversal score table: per baseline x drug ----
    rev = []
    for key in agg:
        rev.append(dict(baseline=key[0], drug=key[1], dose=key[2], n_draws=len(parsed_all[key]),
                        reversal_score=reversal(agg[key], sig) if sig is not None else np.nan,
                        mt_excluded=EXCLUDE_MT))
    pd.DataFrame(rev).sort_values(["baseline", "drug"]).to_csv(OUT / "reversal_scores.csv", index=False)
    if len(acc_df):
        acc_df["mt_excluded"] = EXCLUDE_MT
        acc_df.to_csv(OUT / "anchor_accuracy_vs_measured.csv", index=False)
    print("wrote", OUT)

if __name__ == "__main__":
    main()
