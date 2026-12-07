# PROTOCOL: two-arm CellGemma comparison (pre-registered)

Written 2026-12-04, before any full generation. The only model calls made before this file existed were
short smoke draws used to measure speed and check output format (see "Pre-registration status" below).
Nothing in this file was tuned to a comparison result, because no comparison result exists yet.

## Question
Copeland: "First DOK to the closest thing CellGemma was actually trained on, to establish that they get similar
results. Then DOK to the patient samples."

- **Arm 1 (anchor):** DOK vs the Tahoe-100M cell line(s) most similar to DOK. Tahoe lines are in CellGemma's drug
  training distribution. Where Tahoe measured the anchor's drug response, also score the model's anchor
  prediction against that measured truth. This tests whether the model is accurate in-distribution, which is
  what makes a DOK-anchor agreement interpretable.
- **Arm 2 (patients):** DOK vs patient leukoplakia / PVL epithelial pseudobulks.

## Model and settings (fixed)
- galinilin/cellgemma-e4b-GGUF **Q8_0** only, llama-server `-c 16384`, `n_predict` 8192, stop `<turn|>`.
- Sampler: temperature 0.7, top_k 64, top_p 0.95, min_p 0.0, order temperature -> top_k -> top_p.
- **8 draws** per (baseline, drug, dose). Deterministic seeds (formula in `src/run_two_arm.py`).
- Tahoe decoder vocabulary (19,720 genes). Prompts: existing pipeline's `build_prompt` + turn wrapper, no
  literal `<bos>`. Mean Global prediction = top 1000 of max(0, control + mean_delta_global.tahoe).

## Baselines
| id | source | role |
|---|---|---|
| DOK_lenadj | GSE324461 uninfected DOK n=3, FPKM x gene_length (~count-like), Tahoe-normalized to 1543, log1p | **primary DOK** |
| DOK_fpkm | same, raw FPKM ranking | sensitivity |
| anchor_NCI-H596 | DepMap 24Q2 log2(TPM+1), lung adenosquamous | Arm 1 primary anchor |
| anchor_SW_900 | DepMap 24Q2, lung squamous | Arm 1 squamous anchor + measured-truth anchor |
| LP181919_pooled | GSE181919 leukoplakia epithelial, 4 samples, 183 cells, authors' labels | Arm 2 |
| PVL196296_LesionA/B/C | GSE196296, one PVL, marker-called epithelial (2903 / 3089 / 5047 cells) | Arm 2, per lesion |

DOK flag: the SRA raw reads (about 9.4 GB FASTQ) were not requantified. The deposited matrix is FPKM. The
length-adjusted version (FPKM x gene_length) approximates counts before the Tahoe normalization. DOK_fpkm is run
as a sensitivity check only if compute allows.
Anchor flag: the anchor baselines come from DepMap bulk RNA-seq, which is a proxy for Tahoe's single-cell
baselines (cross-assay). Both anchor baselines are dominated by mitochondrial genes at the top of the cell
sentence. This is reported, not corrected.

## Drug panel (14 drugs, Tahoe dose 5.0 uM; from IDEAS.md)
Celecoxib, Aspirin, Pioglitazone, Rosiglitazone, **Erlotinib (known trial failure, negative control)**, Gefitinib,
Afatinib, Everolimus, Rapamycin, Imiquimod (hydrochloride), Bexarotene, Retinoic acid, Peretinoin, Pentoxifylline.
Known-failure labels: erlotinib and celecoxib. Optional dose arm: erlotinib and celecoxib at 0.5 and 0.05 uM.
SMILES come from Tahoe drug_metadata.

## Representations and metrics
- Parse each draw into signed genes (+/-GENE), keeping the first occurrence. Signed rank score:
  sign / log2(rank + 2). Genes not emitted get 0. Draw-aggregate = mean over the 8 draws.
- **Concordance** between two baselines for the same drug:
  1. Spearman of signed rank scores over the Tahoe vocabulary.
  2. Top-100 signed-set overlap (mean over draw pairs).
  3. Signature-reversal score = -Spearman(predicted score, GSE26549 progression signature direction).
     Agreement = Spearman across the 14 drugs of the two baselines' reversal scores, plus top-3 drug overlap.
- **Null (random-drug pairing):** 1000 pairings of drug i in baseline A with drug j != i in baseline B (seed 20261204).
- **Sampling-noise ceiling:** split-half of the 8 draws (4 vs 4) of the same baseline and drug.
- **Anchor accuracy vs measured truth:** Tahoe pseudobulk DE for the anchor line, plates pooled by inverse-variance
  weighting, then residualized: residual_lfc = pooled LFC - mean over the 14-drug panel (same line, same dose).
  Score = Spearman(predicted signed score, residual_lfc), restricted to the Tahoe vocabulary.
  - Null: the same prediction vs the measured residuals of the other 13 panel drugs.
  - Mean-shift baseline: a residual of 0 for every gene. Its Spearman is undefined, so the operational
    mean-shift comparison is the other-drug null plus top-100 sign agreement vs 0.5.

## Pre-registered success criteria
**A1. In-distribution accuracy (anchor vs Tahoe measured), 5.0 uM, SW 900 primary:**
- PASS if the median over 14 drugs of Spearman(pred, measured residual) > the 95th percentile of the other-drug
  null, AND the median top-100 sign agreement > 0.55.
- NCI-H596 is reported as secondary only. Its measured DE is underpowered (3-55 treated cells per condition,
  0 genes at padj < 0.05 for all 14 panel drugs at 5 uM), so it cannot serve as truth.

**A2. Arm 1 concordance (DOK_lenadj vs anchor), per anchor:**
- PASS if (i) median over drugs of Spearman(DOK, anchor) > 95th percentile of the random-drug null,
  (ii) that median >= 0.5 x the median split-half ceiling of the two baselines,
  (iii) the reversal-score rank correlation across the 14 drugs >= 0.5.
- Interpretation rule: DOK-anchor agreement counts as evidence of reliable DOK predictions only if A1 passes.
  If A1 fails, agreement means the model gives similar (possibly similarly wrong) outputs, and it is reported that way.

**A3. Arm 2 (DOK vs patient baselines):** same three tests as A2, applied to DOK_lenadj vs LP181919_pooled and vs
each PVL lesion. Reported per lesion, not pooled across GSE196296 lesions.

**Negative-control check (descriptive):** do erlotinib and celecoxib rank low on reversal in every baseline?

All criteria are evaluated on the 5.0 uM panel. The dose arm is exploratory.

## Run plan
Full design: 7 baselines x 14 drugs x 8 draws = 784 generations (plus 7 x 4 x 8 = 224 for the optional dose arm).
Runner: `run_all.bat` / `run_all.sh` (resumable; appends to results/completions.jsonl).
Analysis: `python src/analyze_two_arm.py` -> results/analysis/*.csv.

## Anchor choice (decided before any comparison run)
Similarity = Spearman of the DOK profile vs each of the Tahoe 50 lines (DepMap 24Q2 log2(TPM+1)), 18,562 shared genes.
Top 3 by DOK_lenadj: **NCI-H596** (lung adenosquamous) 0.864; **Panc 03.27** (pancreatic adeno) 0.851; **NCI-H2122** (lung adeno) 0.849.
Next: SW 900 (lung squamous) 0.848, rank 4. Other squamous/epithelial candidates: KATO III (gastric signet ring) 0.822,
SNU-1 (gastric adeno) 0.799, C-33 A (cervical squamous) 0.789. Tahoe has no esophageal, skin SCC, oral or head-and-neck line.

**Picked: NCI-H596 (primary anchor) + SW 900 (squamous anchor and measured-truth anchor).**
- NCI-H596: highest expression similarity, and adenosquamous histology (partly squamous).
- SW 900: closest pure squamous line, similarity within 0.016 of NCI-H596.
- Measured truth: both lines have Tahoe pseudobulk DE for all 14 panel drugs at 5.0 uM. NCI-H596 is underpowered
  (3-55 treated cells per condition; 0 genes at padj < 0.05 for all 14 drugs at 5 uM). SW 900 has 483-3202 treated
  cells per condition and a median of 1618 genes at padj < 0.05. So **SW 900 is the measured-truth anchor for criterion A1.**
- Panc 03.27 and NCI-H2122 rank higher than SW 900 on similarity but are not squamous, so they were not picked.

Baseline similarity to DOK (Spearman | top-1000 overlap, vs DOK_lenadj): NCI-H596 0.864 | 0.536; SW 900 0.848 | 0.520;
LP181919 pooled 0.774 | 0.486; PVL LesionA/B/C 0.831/0.835/0.846. The PVL baselines are about as similar to DOK as the anchors.

## Pre-registration status
No full generation had been run when this file was written. One earlier 300-token smoke (DOK, Celecoxib 5 uM) produced
well-formed signed gene tokens. One full-length smoke generation (DOK_lenadj, Celecoxib 5 uM, started 07:07 ET) was still
running on the box CPU when this file was written. It is for timing and format only and is not part of any comparison.

## Amendment 1 (2026-12-04, after the smoke draw, before any comparison run)
The box smoke draw (DOK_lenadj, Celecoxib 5.0 uM, seed 11) was capped at n_predict 4096 and **hit that limit**
(`stop_type = limit`). It emitted 2048 signed gene tokens (1884 unique genes) and had not produced an end token.
So a full ranked list can run past 4096 tokens, and possibly to the 8192 cap.
- The runner default stays `n_predict 8192`, as on the model card.
- The PC smoke (2 generations, `--draws 1 --baselines DOK_lenadj anchor_SW_900 --drugs Celecoxib`) must record
  `tokens_predicted` and `stop_type`. Those two numbers fix the runtime estimate before the full run is launched.
- If many draws hit the 8192 cap, that is reported. The metrics use rank-weighted scores, which are dominated by
  the early ranks, but truncation is still a caveat.

## Amendment 2 (2026-12-04, before any comparison run): measured cell counts and mean-shift definition
- Tahoe `n_cells_trt` in the DE tables is repeated on every gene row. Per condition, the treated-cell counts are
  NCI-H596 5-55 and SW 900 483-3202 (5.0 uM). The "3-55" above should read "5-55".
- Mean-shift baseline: CellGemma's output is already a residual relative to the mean-shift prediction, so a
  mean-shift predictor corresponds to an all-zero residual. Its Spearman is undefined. The operational tests are
  therefore (a) the other-drug null and (b) top-100 sign agreement against 0.5.

## Amendment 3 (2026-12-04, after the PC smoke draws, before any comparison run): mitochondrial gene exclusion
- The MT- exclusion was proposed before the PC smoke completions were analyzed. Disclosure: while implementing it,
  the unmodified analysis script was run once on the 21 PC smoke completions (7 baselines x Celecoxib, Erlotinib,
  Pioglitazone, 5.0 uM, 1 draw) to check for crashes. That run wrote pairwise concordance and anchor-accuracy
  tables before crashing on the empty split-half file, so those numbers existed before this amendment was written.
  The filter itself is mechanical (drop MT- genes) and was not tuned to them.
- `src/analyze_two_arm.py` now drops every gene whose symbol starts with `MT-` from scoring, for every baseline:
  predicted signed-rank scores, top-k signed overlap, reversal scores against `progression_signature.csv`, and the
  measured Tahoe truth (anchor accuracy, including its other-drug null). The Tahoe vocabulary has 13 MT- genes.
  Reason: the anchor baselines (DepMap bulk) are dominated by MT- genes at the top of the cell sentence, and the
  SW 900 predictions put 6-12 MT- genes, almost all `-MT-`, in the first ~25 output tokens.
- On by default. `--no-exclude-mt` restores the old behaviour for a sensitivity check. Every output table records
  `mt_excluded`.
- Ranks are re-numbered over the remaining genes after MT- removal (MT- genes no longer occupy rank slots).
- Also changed (implementation, not criteria): tokens whose gene is not in the Tahoe decoder vocabulary are now
  discarded before ranking, as the model card instructs ("Discard tokens that aren't in the gene list"). In the
  smoke this is < 0.3% of tokens. New parse-QC output `parse_qc.csv` (token counts, duplicates, validity, MT- count,
  sign-alternation breakdown).

## Smoke-test observations on output format (2026-12-04, PC smoke, 21 completions)
- All 21 stopped at the 8192-token limit. Each output holds about 4096 signed gene tokens (2 model tokens per
  signed gene).
- Normal format is strict +/- interleaving (+G -G +G -G ...), i.e. up- and down-regulated residual genes ranked
  together. 16 of 21 completions keep this to the end.
- 5 of 21 lose the interleaving and continue with one sign only (4 all `+`, 1 all `-`), at signed-token positions
  70 (DOK_lenadj / Celecoxib), 128 (LP181919_pooled / Celecoxib), 642 (LP181919_pooled / Erlotinib),
  1279 (LP181919_pooled / Pioglitazone) and 2806 (PVL196296_LesionB / Erlotinib). Genes after the breakdown are
  still valid vocabulary genes and mostly new, but their sign carries no information.
- No output loops (no periodic repetition). Duplicates are 13-50% of tokens and are re-emissions spread across the
  output; top-ranked genes rarely reappear.

## Amendment 4 (2026-12-04 12:11 EST, before the full 14-drug Tahoe-control-baseline SW 900 run): Tahoe-control SW 900 baseline and named-genes score
Approved by Copeland on 2026-12-04. Written before any generation of the 14-drug run with the new baseline.

**Disclosure (results already seen).** Before this amendment was written, these results were known:
- The SW 900 truth gate with the DepMap baseline (anchor_SW_900, 14 drugs x 4 draws): FAIL. Median Spearman 0.031 vs null 95th percentile 0.094; median top-100 sign agreement 0.643.
- The prompt-format audit: the prompts match the model card.
- The 4-drug pilot with the Tahoe-control baseline (Afatinib, Gefitinib, Pioglitazone, Celecoxib; 4 draws each). Named-genes-only Spearman was computed on that pilot after it finished:
  | drug | A1 all genes, DepMap | A1 all genes, Tahoe-control | named-genes, DepMap | named-genes, Tahoe-control |
  |---|---|---|---|---|
  | Afatinib | 0.205 | 0.132 | 0.374 | 0.577 |
  | Gefitinib | 0.066 | 0.215 | 0.095 | 0.650 |
  | Pioglitazone | -0.057 | 0.099 | -0.106 | 0.306 |
  | Celecoxib | 0.004 | -0.001 | 0.007 | -0.009 |
  Top-100 sign agreement, DepMap -> Tahoe-control: 0.76 -> 0.86, 0.71 -> 0.96, 0.47 -> 0.76, 0.46 -> 0.51. Sign-break draws: 4/16 -> 15/16.
  The pilot's named-genes numbers used the interleaved-rank score restricted to named genes, not the within-sign rank defined below.
- The named-genes score and the Tahoe-control baseline were chosen with these pilot numbers in view. The 14-drug run below is the out-of-pilot test: 10 of its 14 drugs were not in the pilot.

**A4.1 Primary truth anchor.** anchor_SW_900_tahoe replaces anchor_SW_900 (DepMap 24Q2) as the primary SW 900 truth anchor for A1.
- Construction: Tahoe-100M raw counts of DMSO_TF (vehicle) cells with cell_line_id CVCL_1731. Within each plate, cells were split at random into groups of k = 20 (CellGemma report Table M.4; seed 20261204). Raw counts were pooled over all k = 20 groups, restricted to the 19,720 Tahoe genes, scaled to 1,543 and log1p-transformed.
- Coverage caveat: 8,861 cells from 744 of 3,388 expression shards, because of Hugging Face rate limits. Plates 4 and 5 are fully covered, plate 9 about half; plates 10, 11 and 14 are not covered. A plate-balanced variant correlates 0.996 with this baseline.
- Source sentence = top 1,000 genes above zero. Mean Global prediction = top 1,000 of max(0, control + mean_delta_global.tahoe), as in the existing pipeline.
- The DepMap anchor_SW_900 results are kept and reported side by side as the comparator.

**A4.2 Primary score (unchanged A1).** Signed rank score = sign / log2(rank + 2), where rank is the position in the interleaved output. The first occurrence of each gene is kept; non-vocabulary and MT- genes are removed and ranks are re-numbered. Genes not named get 0. Draws are averaged. Spearman vs measured residual_lfc over the Tahoe vocabulary (MT- excluded).
- PASS if the median over the 14 drugs > the 95th percentile of the mismatched-drug null (all 14 x 13 = 182 pairs: prediction for drug i vs measured residual of drug j != i), AND the median top-100 sign agreement > 0.55.

**A4.3 Secondary score: named-genes-only (Amendment 4).**
- Parsing follows the model card's parse_genes: the output is split into an up list (+GENE) and a down list (-GENE), each in output order. The first occurrence of a gene within its sign list is kept; non-vocabulary and MT- genes are removed.
- Within-sign rank score: +1 / log2(r_up + 2) for the r_up-th up gene (0-based), -1 / log2(r_down + 2) for the r_down-th down gene. If a gene appears in both lists, the occurrence that comes first in the output decides the sign, and the other is dropped.
- Draws are averaged with equal weight (a gene absent from a draw contributes 0 to that draw).
- Named set for a drug = the genes named (with the decided sign) in at least one of the 4 draws.
- Named-genes Spearman = Spearman(within-sign score, measured residual_lfc) over the named set only.
- Null: the same named-genes Spearman for all 14 x 13 = 182 mismatched pairs (prediction for drug i, with its own named set, vs measured residual of drug j != i on that same set).
- **PASS (secondary) if the median over the 14 drugs of the named-genes Spearman > the 95th percentile of that 182-pair null.** The secondary score cannot overturn the A1 verdict. A pass on the secondary score with an A1 fail is reported as "direction among named genes is informative, overall ranking is not".

**A4.4 Gene-coverage report (descriptive, no pass/fail).** Per baseline and drug:
- genes named per draw and in the 4-draw union;
- share of the Tahoe vocabulary (MT- excluded) named;
- measured significant genes (padj_min < 0.05) named, as a count and a share;
- share of draws ending on their own (stop_type = eos) vs at the 8192 cap;
- sign-alternation breakdown (a run of >= 10 same-sign tokens): number of draws affected and the position;
- named-genes Spearman computed on the alternating prefix only (sensitivity).

**A4.5 Run.** PC, src/run_two_arm_tahoe_baseline.py, --baselines anchor_SW_900_tahoe, 14 panel drugs, 5.0 uM, 4 draws, n_predict 8192, appended to results\completions_sw900_tahoe_baseline.jsonl. The 16 pilot generations are reused, not regenerated (same prompts, seeds and settings). 40 new generations.
**A4.6 Known-failure check (descriptive).** Celecoxib and erlotinib are compared with the other 12 drugs on both scores, top-100 sign agreement and coverage.

## Amendment 5 (2026-12-04 14:11 EST, approved by Copeland; written BEFORE building the exact truth): primary truth switches to CellGemma's own scale

**A5.0 Disclosure (not blind).** Before this amendment was written, the pipeline audit (/workspace/clinical-cellgemma/pipeline_audit/REPORT.md) rescored the existing SW 900 Tahoe-baseline completions against an APPROXIMATE conversion of the Tahoe DESeq2 log2FC to their log1p-LFC scale (x_pert ~= log1p(DMSO_fraction x 2^log2FC x 1543)). That approximate rescore gave median Pearson Δ: mean-shift prior (MDG) 0.323, CellGemma 0.421, with CellGemma above MDG for 9/14 drugs. The Amendment 5 gate below is therefore CONFIRMATORY on the exact cell-level truth, not blind. The criteria were not changed after seeing those approximate numbers; they are the ones suggested in the brief.

**A5.1 Primary truth (replaces the Tahoe DESeq2 log2FC truth as primary; the DESeq2 truth is kept as a secondary/descriptive comparison).**
- Source: Tahoe-100M expression_data raw counts, SW 900 (cell_line_id CVCL_1731), 14 panel drugs at 5.0 uM, and DMSO_TF controls from the SAME plate(s) as each treated condition (plate-matched).
- Pseudobulk (report M.2.2, Table M.4, Tahoe: k = 20): within each (plate, condition), cells are partitioned into non-overlapping micro-pseudobulks of 20 cells (balanced k-means in 50-PC space via linear-sum assignment if feasible; otherwise random within (plate, condition), with a random-vs-clustered sensitivity check). Raw counts are summed within each pseudobulk, scaled to total 1,543, then natural log1p.
- Truth effect vector: delta_truth = mean over treated pseudobulks of log1p(.) - mean over plate-matched DMSO pseudobulks of log1p(.). When a drug is on more than one plate at 5.0 uM, compute per plate and average plates with equal weight (sensitivity: weight by number of pseudobulks).
- Gene set: all measured genes of the Tahoe decoder vocabulary (19,720), no HVG filtering.

**A5.2 Metrics (report M.3.3.2).**
- **Pearson Δ (primary)** = Pearson(delta_pred, delta_truth) over all measured genes, where delta_pred = decoder predicted expression - control = MDG + decoder residual (the card's predicted_lfc).
- DE Spearman LFC = Spearman(delta_pred, delta_truth) over ground-truth significant DEGs.
- Direction match = fraction of ground-truth significant DEGs with sign(delta_pred) = sign(delta_truth).
- Overlap@100 = Jaccard of the predicted top-100 genes by |delta_pred| and the ground-truth significant DEGs.
- Significant DEGs: Wilcoxon rank-sum on the k=20 pseudobulks (treated vs plate-matched DMSO), Benjamini-Hochberg FDR < 0.05.
- Predictions: existing completions only (56 SW 900 Tahoe-baseline + the DepMap-baseline SW 900 completions), released Tahoe decoder, draws averaged. No new generation.

**A5.3 Null and noise ceiling.**
- Mismatched-drug null: Pearson Δ of prediction for drug i vs exact truth of drug j != i (14 x 13 = 182 pairs), per baseline; report its 95th percentile.
- Noise ceiling: cell-level split-half per drug. Treated cells and plate-matched DMSO cells are each split into two random halves; truth_A and truth_B are built exactly as in A5.1; ceiling = Pearson(delta_A, delta_B), averaged over repeated splits, with Spearman-Brown correction to full size reported alongside.

**A5.4 Pre-registered pass criteria (primary baseline: SW 900 Tahoe-control baseline).** PASS only if all three hold:
1. median over the 14 drugs of CellGemma Pearson Δ > median over the 14 drugs of the MDG-only Pearson Δ;
2. median over the 14 drugs of CellGemma Pearson Δ > the mismatched-drug null p95;
3. CellGemma Pearson Δ > MDG-only Pearson Δ for at least 9 of 14 drugs (one-sided sign test reported).
The DepMap-baseline completions are scored the same way and reported, but do not decide the gate. DE Spearman, direction match and Overlap@100 are reported with their own MDG and null comparisons, descriptively.
