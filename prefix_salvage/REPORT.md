# Prefix salvage: does the early part of a capped CellGemma generation carry usable drug-response signal?

Analysis run 2026-12-05, ~07:10–07:25 EST, CPU only on the box (no GPU, no new generations). Every number below comes from a CSV in `tables/`, built by the scripts in this folder from completion files already in the repo. Nothing was deleted or overwritten outside `prefix_salvage/`.

## Verdict

**Truncation does not make tissue baselines usable.** The cheap test fails on the quantitative arm.

1. **Ground-truth arm (SW 900, uncorrected input, 54 capped draws, 14 drugs, exact Tahoe truth).** The best truncation is N ≈ 100–300 signed genes. At that length the capped prefix recovers about 40–50% of the clean draws' residual correlation and about 35–40% of their drug-specific margin. On the project's primary metric, Pearson Δ, it **never beats the mean-shift prior (MDG) alone**: the median per-drug difference from MDG is −0.02 to −0.04 at every N (Wilcoxon p ≈ 0.27). Clean draws beat MDG by about +0.09. Truncation helps compared with using the full capped output (Pearson Δ 0.237 → 0.406). But no truncation length comes close to clean-draw accuracy. The curve is flat from N = 100 to 300 and then falls.
2. **Capping itself is not what costs the accuracy.** The input is. On cultured lines with in-distribution (Tahoe-convention) input, capped draws are as accurate as EOS draws at every prefix length, and at full length they are sometimes better. This holds for Hs 766T (8 drugs, k matched) and for SW 900 within the A6 panel. The SW 900 deficit comes from the off-distribution `Source:`, which also triggers the capping. So the cap is a **symptom**. Truncating it, or fixing termination, removes the symptom but not the cause.
3. **Tissue prefixes are not pure noise.** They are reproducible above chance and drug-specific in 7/7 tissue profiles. They also carry the model's drug identity: Celecoxib-vs-Rapamycin identification against the model's own SW 900 output is 73–80% at N = 200–500, against 50% chance. They are not an echo of the prior. But they are much less reproducible than cultured-line output. Two tissue draws of the *same* drug agree about as much as two cultured draws of *different* drugs. Their emitted directions also agree with the MDG drug-response prior only at chance (0.50, against 0.78 for clean SW 900 and 0.68 for uncorrected SW 900). By every structural measure, tissue sits further out of distribution than the uncorrected SW 900 bridge. **So the SW 900 accuracy numbers above are probably an optimistic upper estimate for tissue.**
4. **Patient-lesion and DOK prefixes** (15 capped draws, single draws) carry no detectable drug identity (mean true-drug rank 5.5–7.0 of 14 across N; chance 7.5).

The answer to "at what length and at what accuracy cost?": if a tissue prefix is used at all, use N ≈ 200. On the truth-bearing model that buys a residual r of about 0.12 against 0.21 for a cultured line (k = 4 draws each), with Pearson Δ no better than the prior. That is not a usable baseline for drug ranking.

## Data used

| arm | file | draws | truth |
|---|---|---|---|
| Primary: capped, off-distribution input | `two_arm/results/sw900_truth/completions.jsonl`, baseline `anchor_SW_900` (uncorrected DepMap-style source) | 54 capped of 56 (2 EOS: Imiquimod, Pioglitazone), 14 drugs × 4 draws | `exact_truth/exact_truth_vectors.npz` (kmeans pseudobulk) |
| Clean ceiling, same line, same drugs | `a6_panel/completions_a6_panel.jsonl`, `anchor_SW_900_tahoe` | 411 EOS (first 4 EOS per drug for the k-matched ceiling; all EOS for the 32-draw ceiling) | same |
| Capped, in-distribution input (control) | A6 panel `anchor_SW_900_tahoe` capped (37; 24 of them Erlotinib) and `Hs_766T_tahoe_k20_v2` (270 capped / 178 EOS) | | SW 900 truth; `exact_truth_hs766t/exact_truth_vectors_hs766t.npz` |
| Tissue (no truth) | `oral_identity_test/completions_oral_identity.jsonl` (41 capped: 7 profiles × Celecoxib/Rapamycin × 3), `tissue_culture_transform/` (113 capped), `ribo_depletion_test/` (35 capped) | 189 capped tissue draws | none |
| Patient/DOK (no truth) | `two_arm/results/sw900_truth/completions.jsonl` (DOK_lenadj, LP181919, PVL A/B/C; Celecoxib/Erlotinib/Pioglitazone, 1 draw each) | 15 capped | none |

`two_arm/results/smoke2/completions.jsonl` was checked. It is byte-identical in content (same seeds) to the corresponding `sw900_truth` draws, so it was excluded as a duplicate. `sw900_tahoe_baseline` has no separate completions; its 56 Tahoe-baseline draws are `two_arm/results/sw900_tahoe_baseline/completions_sw900_tahoe_baseline.jsonl`. These were scored, and they agree with the A6 ceiling (`tables/truth_single_draw.csv`, set `SW900_tahoe_4draw`).

**Definitions.** "N" means the first N signed gene words emitted (`+GENE`/`-GENE`), in emission order. This is about half the BPE token count; the 8,192-token cap ≈ 4,096 signed genes. Decoding uses the Amendment 8 adopted decoder (`decoder_fix/decoder_np_v2.py`: frozen weights and MDG, first-mention dedup plus sign clamp). The control vector is the profile's own control. For the uncorrected SW 900 arm it was re-run with the Tahoe control as a sensitivity check, and the results are near-identical (Fig 1, dotted).
- **Pearson Δ** = r(MDG + residual, truth Δ). This is the project's primary metric.
- **Residual r** = r(residual, truth − MDG). This is the signal beyond the prior.
- **Drug-specific margin** = residual r against the correct drug's truth minus mean residual r against the other 13 drugs' truth.
- Draws are pooled by averaging decoder residuals, which is the project's standard aggregation.

## 1. Accuracy vs truncation length (primary arm) — Fig 1

`figs/fig1_accuracy_vs_truncation_sw900.png` / `.pdf`; `tables/primary_curve_summary.csv`, `tables/primary_per_drug.csv`, `tables/truth_pooled.csv`.

Medians across 14 drugs. Capped = uncorrected SW 900, 4 capped draws pooled per drug. Ceiling = 4 clean EOS draws per drug at full length. Wilcoxon tests are paired by drug.

| N | Pearson Δ | Δ − MDG | Residual r | Drug-specific margin | margin > 0 p | resid r as fraction of ceiling (median per-drug ratio) |
|---|---|---|---|---|---|---|
| 50 | 0.402 | −0.022 | 0.100 | 0.054 | 0.17 | 0.36 |
| 100 | **0.406** | −0.030 | 0.111 | 0.063 | 0.17 | 0.41 |
| 200 | 0.391 | −0.038 | **0.118** | **0.067** | 0.035 | 0.47 |
| 300 | 0.377 | −0.043 | 0.118 | 0.067 | 0.030 | 0.52 |
| 500 | 0.364 | −0.049 | 0.108 | 0.063 | 0.030 | 0.53 |
| 1000 | 0.343 | −0.060 | 0.103 | 0.058 | 0.017 | 0.54 |
| 2000 | 0.317 | −0.077 | 0.099 | 0.054 | 0.013 | 0.51 |
| full (~4,096) | 0.237 | −0.149 | 0.073 | 0.034 | 0.013 | 0.34 |
| **clean ceiling, k = 4** | **0.475** | **+0.093** | **0.208** | **0.139** | | 1 |
| clean, 32 draws | 0.486 | | 0.222 | 0.151 | | |
| MDG prior alone | 0.382 | 0 | | | | |

- Capped is below the ceiling at every N, for all three metrics: Wilcoxon p ≤ 0.0006 for Pearson Δ and residual r, and p ≤ 0.005 for the margin up to N = 2000.
- Δ − MDG is never positive. Wilcoxon p = 0.22–0.30 for N ≤ 2000, which is no better than the prior. At full length it is significantly worse than the prior (p = 0.025).
- The best N was chosen after looking at the curve, so the peak values are optimistic. Even so, the drug-specific margin is only marginally above zero (p = 0.035 at N = 200; p = 0.17 at N = 100).
- Clean draws truncated to the same N stay near their full-length value from N ≈ 100 up (Fig 1, blue). So the gap at matched N is not a length effect.
- Per drug at N = 200 (`primary_per_drug.csv`): the capped prefix keeps some signal for Afatinib (residual r 0.30 vs 0.51 clean) and Bexarotene (0.18 vs 0.49). It collapses for Gefitinib (0.08 vs 0.48), Imiquimod (0.12 vs 0.42) and Pentoxifylline (−0.12 vs 0.41).

## 2. Capping with in-distribution input (control) — Fig 2

`figs/fig2_capping_with_good_input.png`; `tables/hs766t_matched_summary.csv`, `tables/sw900_inpanel_capped_vs_eos.csv`.

- **Hs 766T, 8 drugs**, with equal numbers of capped and EOS draws pooled per drug (k = min(n_capped, n_EOS) ≥ 4). Medians:
  - At N = 200: capped Pearson Δ 0.405 vs EOS 0.405 at the same N and 0.375 at full length; residual r 0.113 vs 0.112 / 0.119.
  - At full length the capped draws have a *higher* residual r (0.164 vs 0.119, p = 0.055) and margin (0.133 vs 0.076, p = 0.008). Pearson Δ is slightly lower (0.346 vs 0.375, p = 0.84).
  - Caveat: Hs 766T is a weak line overall. Its Pearson Δ is about equal to MDG alone (0.396), so this is a low ceiling.
- **SW 900, Tahoe input, same prompts, single draws.** Bexarotene (4 capped), Gefitinib (4), Imiquimod (2), Pioglitazone (2) and Celecoxib (1): the capped prefix reaches the EOS full-length residual r by N ≈ 300–1,000 (Celecoxib's single capped draw by N = 100) and often exceeds it at full length. For example, Gefitinib is 0.536 capped-full vs 0.440 EOS, and Bexarotene 0.527 vs 0.435. Erlotinib (24 capped) is uninformative, because its SW 900 truth carries almost no signal (MDG r = 0.013; EOS residual r = 0.03).

So the capped draws on the uncorrected input are bad because of the input, not because they capped. This matters for paper 2 (see the end of this report).

## 3. Where degeneracy begins — Fig 3

`figs/fig3_degeneracy_onset.png`; `tables/degeneracy_curves_all.csv`, `tables/onset_distribution_by_group.csv`, `tables/tissue_degeneracy_per_draw.csv`, `tables/bridge_per_draw.csv`.

- **There is no sharp inflection.** Degeneracy is gradual. The cumulative duplicate rate rises roughly linearly from the first few hundred genes to about 0.25–0.35 at the cap. The novel-gene rate in a 50-gene window declines steadily from about 1.0.
- **Median first duplicate** in raw tissue draws: position 132.
- **Onset**, defined as the first position where the 50-gene novel rate falls below 0.8. Median (10th percentile):

  | group | median onset (p10) |
  |---|---|
  | tissue raw | 977 (368) |
  | tissue transformed | 961 (418) |
  | patient/DOK | 1,217 (675) |
  | SW 900 uncorrected capped | 669 (347) |
  | Hs 766T capped | 974 (582) |
  | SW 900 Tahoe capped | 590 (486) |

- Below 0.5: medians of about 2,000–2,900 for every group except SW 900 Tahoe capped (median 1,033).
- Tissue degenerates no earlier than the truth-bearing capped draws. In the SW 900 arm, accuracy peaks at N = 100–300, well before the typical onset. **So degeneracy is not what limits the prefix. Even the pre-degeneracy part is weak.** N = 200 sits below the 10th-percentile onset in every group, so it is the defensible cut if a cut is used.

## 4. Reproducibility and drug specificity of tissue prefixes — Fig 4

`figs/fig4_reproducibility_specificity.png`; `tables/reproducibility_specificity.csv`, `tables/specificity_per_profile.csv`, `tables/tissue_pairwise.csv`.

Medians over draw pairs at N = 200:

| comparison | signed-gene Jaccard | residual Pearson |
|---|---|---|
| SW 900 Tahoe EOS, same drug | 0.615 | 0.850 |
| SW 900 Tahoe EOS, different drug | 0.204 | 0.412 |
| raw tissue, same profile, same drug | 0.198 | 0.503 |
| raw tissue, same profile, different drug | 0.062 | 0.252 |
| transformed tissue, same profile, same drug | 0.196 | 0.473 |
| transformed tissue, same profile, different drug | 0.076 | 0.231 |
| raw tissue, different profiles, same drug | 0.074 | 0.174 |
| raw tissue, different profiles, different drug | 0.031 | 0.099 |

- **The prefixes are not a generic list.** The same-drug minus different-drug Jaccard is positive in 7/7 raw tissue profiles at every N from 50 to 500 (sign test p = 0.016; median difference 0.21 at N = 200). It is positive in 22–23/24 transformed profiles (p ≤ 4×10⁻⁵).
- **Drug signal is shared across tissues.** Different tissues given the same drug agree more than different tissues given different drugs (0.074 vs 0.031).
- **Reproducibility is low.** Two tissue draws for the same drug overlap about as much as two cultured draws for different drugs (about 0.20). That is roughly a third of cultured same-drug reproducibility.

## 5. Are tissue prefixes just the prior? Do they carry the drug? — Fig 5

`figs/fig5_bridge_drug_identity_prior.png`; `tables/bridge_summary.csv`, `tables/bridge_celrap_only_rank.csv`, `tables/bridge_per_draw.csv`.

**Not the prior.** The fraction of emitted genes whose sign agrees with sign(MDG) is ≈ 0.50 for tissue at every N (chance). It is 0.78 for clean SW 900, 0.68 for uncorrected SW 900 capped and 0.67 for Hs 766T capped (N = 200). The prefix also does not simply echo the prompt. At N = 200, 40% of raw-tissue prefix genes appear in the prompt's Source top-1,000 (41% in Mean Global), against 44% for clean SW 900.

However, real drug responses *do* share the MDG direction; that is why MDG alone scores r ≈ 0.38. A prefix that ignores that direction is departing from typical drug-response structure, and that is not a good sign.

**Carries the model's drug identity.** Each prefix was scored against the SW 900 Tahoe EOS consensus for each of the 14 drugs. The consensus is the gene+sign pairs emitted in ≥ 25% of that drug's draws, within the first 300 genes, leave-one-out for SW 900 draws.

| N = 200 | Celecoxib/Rapamycin draws: mean rank of true drug (of 14; chance 7.5) | Celecoxib-vs-Rapamycin accuracy |
|---|---|---|
| SW 900 Tahoe EOS | 1.0 | 1.00 (63) |
| raw tissue capped | 2.5 | 0.73 (30/41, binomial p = 0.004) |
| transformed tissue capped | 3.1 | 0.72 (106/148, p = 1.4×10⁻⁷) |
| SW 900 uncorrected capped | 3.75 | 0.50 (4/8) |
| Hs 766T capped | 2.3 | 0.85 (33/39) |
| patient/DOK capped (Celecoxib/Erlotinib/Pioglitazone, all draws) | 6.5 (all 14-way) | n/a |

At N = 500, raw tissue reaches 0.80 (33/41, p = 1×10⁻⁴). The binomial tests treat draws as independent, but draws share a profile, so these p-values are optimistic.

This measures agreement with the model's own cultured-line output for that drug, **not accuracy**. It shows the drug conditioning survives in the tissue prefix. It cannot show that the predicted tissue response is biologically right.

## What could not be tested

- **Tissue accuracy itself.** There is no measured drug-response truth for any tissue profile. Everything said about tissue accuracy is inferred from the SW 900 bridge, and the bridge is probably optimistic (Section 5, MDG agreement).
- **Capping vs input within the uncorrected SW 900 arm.** There are only 2 EOS draws on the uncorrected input, so there is no clean ceiling under the same input. The separation of capping from input relies on the Hs 766T and SW 900 in-panel controls (Section 2).
- **Pooling more capped draws.** The uncorrected arm has only 4 draws per drug, so k > 4 is untested. Hs 766T suggests pooling capped draws behaves like pooling EOS draws, but on that weak line.
- **Drug specificity in tissue** is a two-drug test (Celecoxib and Rapamycin only). Patient/DOK profiles have one draw per drug, so their reproducibility cannot be assessed.
- **Choice of N.** The best N was picked post hoc; no protocol was pre-registered for this analysis.
- Quantization (Q8_0) and sampler settings are the same across all files, so their influence is untested.

## Implications for a second paper

The truncation result is a clean, decisive negative, and it comes with a mechanism. On the truth-bearing failure model, the capped output loses most of its accuracy *before* it degenerates, and in-distribution capped draws are fine. So the cap is a symptom of off-distribution input, not the cause of bad output.

That has a direct consequence for the planned decoding-parameter fixes (repetition penalty, no-repeat-ngram, emitted-token suppression, stop-token bias). They may well make tissue *stop*, but the evidence here predicts that stopped tissue output will be about as weak as the truncated prefix. **Any in-silico fix should be judged by accuracy on uncorrected SW 900 against exact truth, not by stop rate.** This analysis provides that benchmark: capped-prefix residual r ≈ 0.12 vs clean ≈ 0.21 at k = 4.

On its own, this finding supports a section or a figure, not a paper. Paper 2 is viable only if some fix actually moves uncorrected SW 900 accuracy toward the clean ceiling.

## Reproduce

```
cd /workspace/clinical-cellgemma/prefix_salvage
python3 arm_truth.py      # tables/truth_single_draw.csv, truth_pooled.csv   (~2 min, 7 CPU workers)
python3 arm_tissue.py     # tables/tissue_*.csv
python3 arm_bridge.py     # tables/bridge_per_draw.csv
python3 summarize.py      # tables/primary_*, hs766t_*, sw900_inpanel_*, degeneracy_curves_all, reproducibility_*, specificity_*, bridge_summary*, summary_stats.json
python3 figs.py           # figs/fig1..fig5 (.png 300 dpi + .pdf)
```

Shared helpers are in `lib.py`. Logs are `arm_truth.log` and `arm_tissue.log`.
