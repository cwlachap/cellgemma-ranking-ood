# Round-2 DOK OOD tests (EXPLORATORY, PROTOCOL note 2026-12-04 18:00 EST) — run 18:33–18:50 EST

Excluded from all Amendment 6 decisions. PC llama-server (4 slots). Raw: completions_round2_exploratory.jsonl (box copy of PC dok_fix/results/).
Scripts: dok_fix/run_round2_exploratory.py (unchanged, sha256 93ebe035…9cc2), analyze_round2.py, crosscheck_round2.py.

## 1. Capped-length top-DEG mode (n_predict 1024, T 0.7), 3 drugs x 3 draws
- DOK_lenadj_corr_tahoecal: 9/9 hit the 1,024 cap (expected; cap is not EOS). ~500 unique genes per draw, 4–14 duplicates (SW 900: 0–26).
- SW 900 Tahoe: Rapamycin 3/3 and Celecoxib 2/3 stop at EOS before 1,024; Erlotinib 3/3 cap.

| metric | DOK within-drug | DOK between-drug | SW 900 within | SW 900 between |
|---|---|---|---|---|
| top-25 signed Jaccard | 0.37 | 0.06 | 0.48 | 0.14 |
| top-50 | 0.33 | 0.08 | 0.52 | 0.13 |
| top-100 | 0.33 | 0.09 | 0.62 | 0.13 |
| top-200 | 0.31 | 0.09 | 0.65 | 0.13 |
| decoded residual Spearman (19,720 genes) | 0.32 | 0.08 | 0.50 | 0.13 |
| nearest draw is same drug (top-100) | 9/9 | | 9/9 | |
| sign agreement on shared top-200 genes | 1.00 | | 1.00 | |

- DOK vs SW 900 same-drug agreement of decoded residuals: Spearman 0.014 / 0.014 / 0.019 (Celecoxib / Erlotinib / Rapamycin), no better than different-drug pairs (−0.005 to 0.032).
- SW 900 accuracy under the cap vs exact truth (Pearson Δ, 3 draws): Celecoxib 0.331 (full 4-draw 0.327), Erlotinib 0.083 (−0.040), Rapamycin 0.441 (0.454). The cap costs little in-distribution.

Reading: DOK's head gene list is reproducible within a drug and distinct between drugs (about half of SW 900's within-drug overlap, same 9/9 drug identification), so the 1,024-token mode removes the runaway problem as a technical blocker. It does not show the DOK head is right: it shares nothing with SW 900's response to the same drug, and no DOK drug-response truth exists to check it. Feasibility signal only; adoption would need its own pre-registered amendment and a DOK truth.

## 2. Dilution boundary (validated sampler, 8,192), SW 900 share w = 0.30 / 0.35 / 0.40, Celecoxib + Rapamycin, 1 draw
All 6 capped at 8,192 with 790–1,060 duplicates. With the earlier w = 0.25 (cap) and w = 0.50 (EOS), the boundary is between 0.40 and 0.50: the Source must be at least ~half SW 900 before the model terminates.

## 3. Greedy decoding (T = 0.0), Celecoxib + Rapamycin, 1 draw
DOK: both capped at 8,192 (673 and 883 duplicates). SW 900: both EOS (2,101 and 525 tokens). Greedy does not fix DOK.
