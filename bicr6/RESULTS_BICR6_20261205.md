# BICR6 L1000 validation of CellGemma: results (Amendments 7 / 7a / 7b)

Written 2026-12-05 ~00:25 EST. Scoring only: no generation was re-run. Inputs (sha256 identical on the box and the PC):
- LINCS-native arm: completions_bicr6_lincs_native.jsonl, 320 draws (10 drugs x 32), sha256 42a79b13…3d90f
- RDKit-canonical arm: completions_bicr6_rdkit.jsonl, 320 draws (10 drugs x 32), sha256 1ad5439b…d388c
  (the brief said 310/310; the file actually has 320 rows, draws 0-31 for all 10 drugs, no duplicates)
- Prompts: prompts_bicr6.jsonl (7ba02ee7…0cde2b), prompts_bicr6_rdkit.jsonl (54ae755d…b0d21d)

Scorers, frozen before any result was seen: score_bicr6.py / score_bicr6_rdkit.py (primary: card-form reconstruct,
last-write-wins, no clamp, l1000 decoder, 11,923 genes), score_bicr6_secondary_v2.py (dedup+clamp),
compare_smiles_formats.py (A7b head-to-head). A previous worker wrote results_* folders at 00:15. I re-ran every
scorer from scratch into verify_20261205/ and all 16 output files match those folders byte for byte.

## Criteria actually pre-registered (note: these differ from the A6 C1/C2/C3 shape)
Amendment 7 fixed **B1** (Pearson) and **B2** (ranking) for BICR6 and explicitly dropped the A6 known-failure
criterion: EGFR TKIs acting in an EGFR-driven HNSCC line count as expected effects, not failures. Amendment 7b says
B1/B2 are judged on the winning SMILES arm only, and the losing arm is descriptive.
- B1: median over 10 drugs of Pearson(delta_pred, truth) > median Pearson(MDG, truth) AND > p95 of a 20,000-perm shuffled-drug null.
- B2: Spearman across the 10 drugs between CellGemma and truth progression-signature reversal > 0 AND > p95 of a 20,000-perm null.
- PASS = B1 and B2.

## Headline
| | LINCS-native | RDKit canonical (winner) | SW 900 Tahoe A6 (descriptive) |
|---|---|---|---|
| EOS rate | 320/320 (100%) | 320/320 (100%) | 91.7% |
| Median tokens | 664.5 | 708 | – |
| Median Pearson CellGemma (frozen) | 0.241 | **0.262** | 0.478 |
| Median Pearson CellGemma (dedup+clamp) | 0.241 | 0.263 | – |
| Median Pearson MDG prior | 0.197 | 0.197 | 0.382 |
| Shuffled-drug null p95 (Pearson) | 0.242 | 0.249 | – |
| **B1 Pearson** | FAIL (0.2408 < 0.2417) | **PASS** | – |
| Drugs CG > MDG | 9/10 | 9/10 | – |
| Median residual Pearson | 0.120 | 0.129 | – |
| Ranking agreement (Spearman, 10 drugs) | 0.176 | 0.418 | 0.235 |
| Ranking null p95 | 0.552 | 0.552 | 0.455 |
| **B2 ranking** | FAIL | **FAIL** | FAIL |
| Ranking bootstrap 95% CI | [-0.01, 0.36] | [0.36, 0.59] | – |
| Exact top-1 (own truth ranked first of 10) | 3/10 | 4/10 | – |
| **A7 overall** | FAIL | **FAIL (B1 pass, B2 fail)** | FAIL |

Dedup+clamp (secondary, no pass/fail) changes nothing that matters: +0.0003 median Pearson in both arms, same
9/10 beats-MDG, same top-1 counts, null p95 0.242 / 0.250. Sign-inversion on the l1000 decoder: 19.9% (RDKit) /
19.3% (LINCS) of +GENE tokens decode negative, and about 5.5% of -GENE tokens decode positive. Even so, clamping them barely moves
the aggregate prediction (mechanism not separately checked).

Saturation: median Pearson is flat from 8 to 32 draws (RDKit 0.263 / 0.265 / 0.262), so more draws would not change the verdict.
The bootstrap over draws for the median Pearson is narrow (RDKit 95% CI 0.259-0.265, LINCS 0.236-0.244).

## Which SMILES format is better
**RDKit canonical wins under the pre-registered A7b rule:** median Pearson 0.262 vs 0.241, difference -0.022,
which is larger than the 0.005 tie band. RDKit is better on 8 of 10 drugs. Paired mean difference (LINCS - RDKit) is
-0.026 [95% CI -0.053, -0.004]. RDKit is also ahead on residual Pearson, ranking (0.42 vs 0.18) and top-1 (4 vs 3).
The bootstrap of the median difference just reaches zero ([-0.099, +0.0004]).

Caveat, important for interpretation. Most of the win comes from vorinostat (+0.142) and palbociclib (+0.061). If I drop
vorinostat, the medians are 0.246 vs 0.247, a tie that would go to LINCS-native. Also, the 3 drugs whose prompts are
byte-identical between arms (afatinib, gefitinib, panobinostat) use the same seeds, yet produced 0/96 identical
completions. The llama-server output is therefore not deterministic under parallel slots, and
the per-drug arm differences on those 3 drugs (|diff| <= 0.005) give a rough noise floor. The vorinostat and
palbociclib gaps sit well above that floor, so the RDKit advantage is real for those drugs. As a general claim
("RDKit SMILES is better for L1000"), it is modest and rests on two drugs.

## Per-drug results (frozen scorer; Pearson vs truth over 11,923 genes)
| Drug | Dose | MDG | LINCS-native | RDKit | RDKit dedup+clamp | RDKit residual r | RDKit own-truth rank |
|---|---|---|---|---|---|---|---|
| panobinostat (HDACi) | 10 uM | 0.225 | 0.416 | 0.420 | 0.422 | 0.439 | 1 |
| vorinostat (HDACi) | 10 uM | 0.206 | 0.236 | 0.377 | 0.382 | 0.445 | 2 |
| palbociclib (CDK4/6) | 10 uM | 0.188 | 0.298 | 0.359 | 0.372 | 0.367 | 1 |
| trametinib (MEK) | 10 uM | 0.229 | 0.279 | 0.310 | 0.313 | 0.246 | 1 |
| gefitinib (EGFR) | 10 uM | 0.259 | 0.278 | 0.278 | 0.278 | 0.078 | 1 |
| erlotinib (EGFR) | 10 uM | 0.245 | 0.246 | 0.247 | 0.247 | -0.019 | 2 |
| selumetinib (MEK) | 10 uM | 0.058 | 0.100 | 0.121 | 0.124 | 0.180 | 8 |
| afatinib (EGFR/HER2) | 10 uM | 0.093 | 0.109 | 0.113 | 0.113 | 0.042 | 7 |
| atorvastatin | 1.11 uM | 0.056 | 0.055 | 0.055 | 0.055 | -0.096 | 9 |
| calcitriol | 10 uM | -0.103 | -0.081 | -0.089 | -0.089 | 0.079 | 10 |

(Ranks are 1 = the drug's own truth is the best match among the 10 truths. LINCS-native own-truth ranks: panobinostat 1,
palbociclib 1, gefitinib 1, erlotinib 2, trametinib 4, vorinostat 5, afatinib 7, selumetinib 8, atorvastatin 9, calcitriol 10.)

## Control / "known-failure" behaviour (descriptive; A7 has no known-failure criterion)
- **Where the model adds drug-specific signal:** HDAC inhibitors, CDK4/6 and MEK. These are the large, stereotyped L1000
  responses, and residual Pearson there is 0.18-0.45.
- **EGFR TKIs (erlotinib, gefitinib, afatinib):** CellGemma is only about 0.00-0.02 above MDG, and residual r is about 0. The model
  essentially returns the generic prior for EGFR blockade in this EGFR-dependent HNSCC line. That counts as a miss on the
  biology we care most about for head and neck, not a pass.
- **Weak/negative controls:** atorvastatin at 1.11 uM, a small truth effect, gives CG = MDG (0.055 vs 0.056) with no
  spurious signal invented, which is correct behaviour. Calcitriol truth anti-correlates with the MDG prior (-0.10). CellGemma
  moves it only slightly (-0.089), so it inherits the prior's wrong direction.
- Many predictions match the *gefitinib* truth best (it is the most "generic" response well). That pattern is why ranking stays weak.

## Noise ceiling (single-replicate L1000 truth)
Cross-dose truth agreement (1.11 vs 10 uM, same drug), median over 8 drugs: about 0.52 (range 0.15 afatinib to 0.85
panobinostat). Median truth SD is 0.48 vs DMSO leave-one-out SD 0.26. One well per signature caps achievable r,
especially for afatinib, erlotinib and gefitinib.

## Verdict
- **BICR6 does NOT pass where SW 900 failed.** Ranking (B2) fails again: 0.418 vs null p95 0.552 for the winning RDKit arm
  (SW 900: 0.235 vs 0.455). It is closer to the null threshold than SW 900 in absolute terms, and the
  bootstrap CI excludes 0, but it does not clear the pre-registered bar. Amendment 7 is a FAIL overall.
- **Pearson (B1) passes on the winning arm:** 0.262 vs MDG 0.197 and vs null p95 0.249, with 9/10 drugs above MDG. The margin over
  the shuffled-drug null is thin (+0.013), so most of the correlation is shared, drug-agnostic response. The LINCS-native arm
  misses B1 by 0.001.
- This matches the card's "L1000 unseen cell line" regime (card: 0.15 vs mean-shift 0.13) and somewhat exceeds it. Absolute
  numbers are below SW 900 Tahoe (0.478 vs 0.382), but that comparison is descriptive only (different assay, decoder, gene space,
  replicate depth).
- **SMILES format:** RDKit canonical wins under the A7b rule. The advantage is driven mainly by vorinostat and palbociclib and
  is not robust to dropping vorinostat.
- **Generation is clean:** 100% EOS in both arms vs 91.7% on SW 900, so BICR6 L1000 prompts are fully in distribution.

## Files
- Primary: results_lincs_native_32/, results_rdkit_32/ (summary.json, per_drug.csv, generation_qc.csv, saturation.csv, pred_vs_truth_matrix.csv)
- Secondary dedup+clamp: results_lincs_native_32_secondary_v2/, results_rdkit_32_secondary_v2/
- Head-to-head: results_smiles_headtohead/
- Independent re-run (byte-identical): verify_20261205/
