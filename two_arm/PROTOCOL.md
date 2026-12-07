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

## Amendment 6 (2026-12-04 15:29 EST, approved by Copeland): exact-truth scale, second truth line, 32-draw design, and a pre-registered reproduction gate

**A6.0 Disclosure (not blind).** This amendment is written after all of the following were already known. None of the criteria below is blind to them.

- The Amendment 5 exact SW 900 truth was built and scored (exact_truth/REPORT.md, about 14:50 EST). On the primary setup (balanced k-means k = 20 pseudobulks, equal-weight plate averaging, all 19,720 genes, SW 900 Tahoe-control baseline, existing 4-draw completions averaged) the median Pearson Δ was **0.457 for CellGemma** and **0.382 for the mean-shift prior (MDG)**, and CellGemma beat MDG on 9/14 drugs. The Amendment 5 gate **FAILED**, on criterion 2 only: median CellGemma Pearson Δ 0.457 is not above the pair-level mismatched-drug null p95 **0.523**. Criteria 1 and 3 passed.
- The cause recorded for that failure, descriptive and post hoc: the 14 exact-truth drug vectors overlap each other. Truth–truth cross-drug Pearson (182 ordered pairs, diagonal excluded): **median 0.224, p95 0.625**; Bexarotene–Pioglitazone **0.79**, Gefitinib–Pioglitazone 0.70, Imiquimod–Pioglitazone 0.67. A separate drug-label permutation null of the matched median (20,000 re-pairings) had p95 0.368, and the matched median 0.457 exceeded it (p < 0.0001). That permutation result was labeled descriptive and was not a gate. It does not reverse the Amendment 5 failure.
- The DOK readiness checks (dok_readiness/REPORT.md) and the uninserted draft dok_readiness/AMENDMENT_6_DRAFT.md. That draft's own disclosure says the Amendment 5 exact-truth result had not been read when the draft was written. This amendment has read it. The draft was a proposal for DOK and patient concordance; it is updated here and is not itself the protocol text.
- The anchor re-rank against corrected DOK (dok_readiness/ANCHOR_RERANK.md). DepMap 24Q2 shared-gene Spearman vs DOK_lenadj_corr: NCI-H596 0.863, Panc 03.27 0.851, NCI-H2122 0.848, SW 900 0.848 (rank 4), Hs 766T 0.847 (rank 5). Tahoe DMSO vs DOK_lenadj_corr: SW 900 rank 34/50, Spearman 0.740, top-50 overlap 8%. The best Tahoe-DMSO line, SW1417, is only 0.789. No official Tahoe line is a close transcriptional proxy for DOK. Hs 766T is the well-powered line whose keratin program resembles DOK; it is pancreatic adenocarcinoma, not squamous.
- The survey of the other CellGemma fine-tuning sets (ANCHOR_RERANK.md section 8). L1000 cell info contains one HNSCC line, BICR6 (hypopharynx), but its per-line compound/dose coverage is unconfirmed, it is absent from the Phase I cell-info table, and L1000 is bulk and needs the `l1000` decoder. EmeraldBay's 52 lines and SciPlex 3 (A549, K562, MCF7) contain no oral / HNSCC / esophageal-squamous / keratinocyte line. TISCH2 has HNSCC/OSCC patient cohorts, mostly annotated treatment-naive, and the model card does not say whether they were in CellGemma's fine-tuning split. None of these is a usable oral drug-screen truth line.
- The existing SW 900 Tahoe-control completions are **4 draws** per drug (56 completions, 14 drugs, 5.0 uM). The 0.457 / 0.382 figures are those 4-draw averages. No 32-draw completion set exists for this panel.
- No new generation has been run for this amendment. The reproduction in A6.4 has not been run at the time this text is appended; its verdict is recorded separately after the frozen scorer is run, and it is not part of this pre-registration text.

**A6.1 Primary truth scale (locks Amendment 5).** The primary measured truth is the CellGemma-scale effect: log1p of depth-1,543 k = 20 pseudobulks, mean over treated pseudobulks minus mean over plate-matched DMSO pseudobulks, equal-weight across plates, all 19,720 Tahoe decoder genes. It is **not** Tahoe DESeq2 log2FC. DESeq2 log2FC stays a secondary descriptive comparison only. The prediction used for Pearson Δ is the Amendment 5 reconstruction: `decoder_np.reconstruct`, delta_pred = MDG + decoder residual, draws decoded one by one and averaged. The card-clipped form used in dok_readiness/scoring/score_dok_arms.py (delta = max(0, control + MDG) − control + residual) is a different prediction. It is not the reproduction target. On the SW 900 Tahoe-control profile, 897 genes have control + MDG < 0, and that clip moves the MDG median from 0.382 to 0.383 at 3 decimal places.

**A6.2 Truth lines.**
- **Primary truth line: SW 900**, Tahoe-control baseline. It remains the technical gate. It is not a close stand-in for DOK.
- **Second truth line: Hs 766T**, keratin-aware. Same 14-drug panel, same 5.0 uM, same exact-truth scale, once an exact-truth table exists for it. A compound that scores on one line and not the other is reported as a disagreement, not used to drop either line.
- **Do not treat the SW 900 Tahoe-control profile as a stand-in for DOK_lenadj_corr.** Corrected DOK vs that SW 900 Tahoe-control profile is Spearman 0.739 with low top-50 overlap (the re-rank's Tahoe-DMSO figure for SW 900 is 0.740 / 8%). DOK_lenadj_corr is the primary DOK baseline: GSE324461 uninfected N1–N3, FPKM × exon-union gene length, Ensembl-mapped to Tahoe gene_metadata symbols.
- No other CellGemma fine-tuning set supplies a usable oral drug-screen truth line (A6.0). BICR6 is not adopted.

**A6.3 Draws (future predictions only).** Future predictions use **32 draws** per (baseline, drug, dose), matching the AmeloScreen high-N precedent (cellgemma-screen/docs/GATES.md, gating_n_samples = 32 and bootstrap over the 32 draws; PILOT_RUNBOOK.md section 11a, 32-draw separate cache). Draws are decoded one by one; the prediction is the mean over draws.
- **Bootstrap over draws:** resample the draws of a (baseline, drug) with replacement, recompute the draw-averaged prediction and its scores, and report the bootstrap distribution (seed 20261204). This is a sampling-noise description, not a substitute for the drug-null tests.
- **Saturation:** on the same 32-draw set, score nested prefixes of **8, 16, and 32** draws (the first 8, first 16, and all 32, by draw index) and report whether the median scores and the drug ranking have stabilized. The existing 4-draw SW 900 set cannot support this saturation check.
- The reproduction step (A6.4) does **not** generate 32 draws. It rescores the existing 4-draw completions, because those are the completions behind 0.457 / 0.382.

**A6.4 Pre-registered reproduction gate, before any new generation.**
(a) The frozen scoring path must reproduce, on the original 14 SW 900 drugs, 5.0 uM, SW 900 Tahoe-control baseline, existing 4-draw completions, exact k-means / equal-plate truth:
- median CellGemma Pearson Δ = **0.457**
- median MDG Pearson Δ = **0.382**
Tolerance: each median, rounded to 3 decimal places, must equal the published value. Equivalently, the absolute difference from the published 3-decimal value must be at most 0.0005. If either median fails, the run **stops**. No fresh SW 900 panel generation, no Hs 766T panel generation, and no DOK or patient arm is started.

**A6.5 Pre-registered success criteria for later work (not evaluated by the reproduction step).** These are prospective. They do not rewrite Amendment 5.
A later SW 900 (and, separately, Hs 766T) evaluation is a clinical success only if all of the following hold, on the exact-truth scale of A6.1:
1. **Reversal ranking.** Reversal score = −Spearman(vector, GSE26549 progression signature), signature genes restricted to the Tahoe vocabulary. The ranking agreement is the Spearman, across the 14 drugs, between the CellGemma reversal scores and the exact-truth reversal scores. CellGemma's ranking agreement must be positive and must exceed both the MDG prior's ranking agreement and the shuffled-drug null of that agreement (below).
2. **Beat both the mean-shift prior and a shuffled-drug null.** Median over the 14 drugs of CellGemma Pearson Δ > median over the 14 drugs of the MDG Pearson Δ, **and** that same CellGemma median > the 95th percentile of a drug-label permutation null (permute the 14 drug labels of the truths relative to the predictions; 20,000 permutations; seed 20261204; statistic = median of the 14 matched Pearson Δ values). The shuffled-drug null is this permutation null. It is not the Amendment 5 pair-level mismatched-drug null.
3. **Known-failure drugs land low.** On the CellGemma reversal ranking of the 14 drugs (rank 1 = strongest reversal of the progression signature), both **erlotinib** and **celecoxib** are in the lower half, i.e. rank 8 or worse.
4. **Class-level, not close-analogue, scoring.** Drug-identification credit is reported at class level as well as at exact-drug level. Classes, from the panel notes: COX (Celecoxib, Aspirin); PPAR-gamma (Pioglitazone, Rosiglitazone); EGFR/ERBB (Erlotinib, Gefitinib, Afatinib); mTOR (Everolimus, Rapamycin); retinoid/RXR/RAR (Bexarotene, Retinoic acid, Peretinoin); TLR7 (Imiquimod); PDE (Pentoxifylline). A prediction's top-ranked exact-truth vector is a class-level hit if that truth belongs to the same class as the predicted drug, even when it is a close analogue rather than the identical drug. Exact-drug top-1 rate is still reported. Class-level credit is not used to overturn the Amendment 5 failure.

**A6.6 Amendment 5 null failure stands.** Amendment 5 criterion 2 failed: median CellGemma Pearson Δ 0.457 vs pair-level mismatched-drug null p95 0.523. That pair-level null is inflated by real cross-drug overlap among the exact truths (median 0.224, p95 0.625, Bexarotene–Pioglitazone 0.79). This amendment does **not** relax, replace, or retroactively pass Amendment 5. The shuffled-drug permutation null in A6.5 is a new prospective criterion for later runs. The previously reported permutation result (matched median 0.457 vs permutation p95 0.368) remains descriptive and post hoc.

**A6.7 DOK and patient arms (from the draft, updated).** Primary DOK baseline: **DOK_lenadj_corr**. Patient baselines: LP181919_pooled_corr and PVL196296_LesionA/B/C_corr, reported per lesion. Anchor for concordance: anchor_SW_900_tahoe, existing completions, not a DOK substitute. Representations follow the draft: decoded predicted delta, decoder residual, signed-rank score; MT- excluded from DOK/patient concordance scoring (Amendment 3). Because the shared mean-shift component inflates full-delta agreement, decoder-residual concordance stays a co-primary for those arms, as the draft proposed. The draft gate that DOK arms run only if Amendment 5 passes is **not met**: Amendment 5 failed. This amendment does not authorize DOK or patient generation. Those arms wait for (i) a pass of the reproduction gate A6.4 and (ii) a separate approval from Copeland.

**A6.8 What this amendment starts.** Only the reproduction check A6.4, on the box, using existing completions and the frozen exact truth. No new generation. Stop after the reproduction verdict.


## Exploratory DOK readiness note (2026-12-04 15:43 EST, approved by Copeland)

**Label: EXPLORATORY, readiness-only.** This note is written before any generation for this short DOK test. The run is not confirmatory. It is excluded from Amendment 6's pre-registered decisions (A6.4 reproduction gate, already PASS; A6.5 later success criteria). It does not start the full 32-draw DOK run, the SW 900 / Hs 766T panel, or the patient arms. A6.7 said DOK generation waited for a separate approval; Copeland's request "Run a short DOK test..." is that approval, and only for this short exploratory test.

**What was already known when this note was written.** Amendment 6 (above) and the reproduction verdict PASS (amendment6_repro/REPRODUCTION_VERDICT.md, 15:30 EST): median CellGemma Pearson Δ 0.45665 (0.457) and median MDG Pearson Δ 0.38224 (0.382). Prior PC smoke draws on DOK/patient baselines ran to the 8,192-token cap (~96.5 s/draw, ~85 tok/s). The SW 900 exact-truth reversal ranking below was computed on the box before this note, from exact_truth/exact_truth_vectors.npz, and is used only to choose the drug subset.

**Design, fixed before generation.**
- Baseline: DOK_lenadj_corr only (dok_readiness/prompts/prompts_DOK_lenadj_corr.jsonl; control dok_readiness/baselines/control_DOK_lenadj_corr.json). Dose: 5.0 uM.
- Drugs (8): Celecoxib, Erlotinib (failed chemoprevention trials; expected low), Afatinib, Rapamycin (top two SW 900 exact-truth reversal scores: +0.150, +0.138), Retinoic acid (retinoid), Rosiglitazone (PPAR-gamma), Gefitinib (EGFR; lowest SW 900 exact-truth reversal, -0.126), Everolimus (mTOR).
- Draws: 4 per drug (draws 0–3), 32 generations total for the preliminary set. The 1-draw smoke test is draw 0 of one of these drugs and counts toward the 4. Speed-test generations, if they are valid draws of these drugs with the recorded seeds, also count toward the 4. No draws beyond 4.
- Sampler: temperature 0.7, top_k 64, top_p 0.95, min_p 0.0, samplers [temperature, top_k, top_p], stop `<turn|>`, n_predict 8192. Seed = 100000 * BASELINE_ORDER.index(baseline) + 100 * int(prompt_sha[:4], 16) % 1000 + draw, as in dok_readiness/runner/run_two_arm_dok.py (DOK_lenadj_corr index 10).
- Parallelism: compare 1, 2 and 4 server slots. Restart llama-server only if a different slot count is required, using the same model and flags otherwise, with -c scaled so each slot keeps at least 8192 + prompt tokens. The server found running is PID 21892, `--parallel 1 -c 16384`.

**Scoring, fixed before generation.**
- Decoder: frozen decoder_np.reconstruct from amendment6_repro (sha256 of decoder_np.py 6daa2bdb…8167, weights 237837ba…a1ce). Residual = the decoder residual returned as the first value of reconstruct; full predicted delta = MDG + residual. The card-clipped score_dok_arms.py reconstruction is not used as the primary.
- Primary exploratory score: reversal of the decoder residual, −Spearman(residual, GSE26549 progression signature), signature genes restricted to the Tahoe vocabulary, MT- genes excluded (Amendment 3). Rank 1 = strongest reversal.
- Comparisons: (i) the mean-shift prior MDG, whose reversal is a single drug-invariant number, and the full delta MDG + residual; (ii) a shuffled-drug null: permute the 8 drug labels of the DOK residual-reversal scores against the SW 900 exact-truth reversal scores on the same 8 drugs (20,000 permutations, seed 20261204) and compare the observed cross-drug Spearman. This null is descriptive for this exploratory subset. It is not an Amendment 6 decision.
- Uncertainty: bootstrap over the 4 draws (resample draws with replacement, seed 20261204) and report the spread of each drug's reversal and of its rank. Four draws is underpowered; ranks will be described as preliminary.

## Exploratory DOK baseline-fix note (2026-12-04 17:12 EST, Copeland: "Stop current test. Fix it and rerun" / "fix it")

**Label: EXPLORATORY, readiness-only. Excluded from all Amendment 6 decisions (A6.4, A6.5).** The full 32-draw DOK run, the SW 900 / Hs 766T panel, and the patient arms are not started. Backup before this append: PROTOCOL_before_dok_fix_note_20261204.md. Working files: dok_fix/.

**OOD finding.** The prelim on DOK_lenadj_corr was stopped: 31/32 draws ran to the 8,192-token cap (median 4,096 signed genes, ~1,063 duplicates), so its ranking is invalid. The prompt format and tokenization were identical to the working SW 900 Tahoe baseline. The cause is in the `Source:` gene list, not the Mean Global list (splice test). External bulk profiles (DOK FPKM×length, DepMap TPM) carry a platform distortion against Tahoe single-cell pseudobulks that correlates with gene length (rho 0.53; ribosomal and MT genes are over-ranked). Correcting it with a Tahoe/DepMap per-gene platform factor (median over 47 lines) restored EOS for SW 900 DepMap (control confirmed). It did **not** restore EOS for any DOK-only variant tried (full or partial factor, MT kept, consensus weighting, shrinkage toward the Tahoe median, a GSE224317 counts profile, raw or corrected). Across 22 Source variants, EOS appeared only when the Source was recognisable as one specific Tahoe training line (nearest-line Kendall ≥0.43, clearly ahead of the second-nearest). Every DOK-only Source was ≤0.40 with no unique nearest line. Ribosome count, MT share and gene length were not sufficient. Interpretation: CellGemma does not terminate reliably for a cell identity outside its Tahoe training lines. DOK is out of distribution for the model, and part of the distortion comes from the external-bulk platform.

**Workaround used for this rerun (not a DOK-only baseline).** DOK_tahoecal_SW900hybrid_w0.5 = 0.5 × DOK_lenadj_corr_tahoecal + 0.5 × anchor_SW_900_tahoe, in linear depth-1543 space, then log1p. It is keratin-led (EGFR, KRT17 #2, KRT14 #8, KRT6A #13, KRT5 #14) with MT share 0.56%, and it is half SW 900 by construction. Rerun: same 8 drugs, 5.0 uM, draws 0–3, seed index 28, 4 slots, scored with a copy of the frozen score_prelim.py (only the paths and baseline filter changed). Result: 24/32 EOS. All 8 caps are Erlotinib and Gefitinib (Erlotinib also capped 4/4 on pure anchor_SW_900_tahoe). Its ranking is exploratory, underpowered at 4 draws, contaminated by SW 900 identity, and must not be read as a DOK result.

## Exploratory OOD-mitigation note: sampling and scorer changes (2026-12-04 17:46 EST, Copeland: "Try to find one")

**Label: EXPLORATORY. These tests change the validated sampling harness or the scorer, and they are excluded from all Amendment 6 decisions and from any confirmatory DOK or patient analysis.** Written before any of the tests below run. Backup: PROTOCOL_before_dok_ood_sampling_note_20261204.md. No full 32-draw panel and no SW 900 / Hs 766T Amendment 6 panel is started. Work folder: dok_fix/ (scripts) and dok_ood_research/ (sources).

Already run before this note, with no sampling change (prompt text only, validated sampler): technical-report prompt variants on DOK_lenadj_corr_tahoecal (Cell name/Cell line description metadata, the unconditioned no-prior regime, the alternate Mean Global instruction wording, and an L1000 prior).

Planned tests (a few draws on 2–3 drugs each; judged on stop=eos rate, signed-gene count, duplicates vs the SW 900 Tahoe reference):
1. **No-repeat constraint (sampling change):** generation in chunks, with every gene token already emitted banned through llama.cpp `logit_bias` for the rest of the draw. Temperature, top_k, top_p, stop and seed scheme are otherwise unchanged.
2. **DRY repetition sampler (sampling change):** llama.cpp DRY (`dry_multiplier`, `dry_base`, `dry_allowed_length`) added to the validated sampler. Plain presence/frequency penalties are not used: output tokenizes as a separate sign token plus a gene token, so those penalties would hit the sign tokens and push the model toward stopping artificially.
3. **Truncated-output scoring (scorer change):** score only the first N first-mention signed genes (e.g. N = 50–400) of each draw with the frozen decoder, applied offline to existing completions. This is equivalent to a shorter max length with the same seed.

Any result from these tests is a feasibility signal only. If one is adopted later, it needs its own pre-registered amendment with an SW 900 Tahoe in-distribution check under the same change.

## Exploratory OOD-mitigation note, round 2: dilution boundary, greedy decoding, capped-length mode (2026-12-04 18:00 EST, Copeland: "Try to find one")

**Label: EXPLORATORY. Written before any of the tests below run. Excluded from all Amendment 6 decisions and from any confirmatory DOK or patient analysis.** Backup: PROTOCOL_before_dok_ood_round2_note_20261204.md. No full 32-draw panel and no SW 900 / Hs 766T Amendment 6 panel is started. New files only; nothing deleted or overwritten.

Already completed under the 17:46 EST note, all on DOK_lenadj_corr_tahoecal, Celecoxib and Rapamycin, 1 draw each: the five technical-report prompt-format variants (Cell name / Cell line description metadata, unconditioned regime, alternate Mean Global instruction, L1000 prior), the DRY repetition sampler, and the no-repeat logit_bias ban. All 14 draws hit the 8,192-token cap; none reached EOS.

Planned round-2 tests (2-3 drugs, few draws; judged on stop=eos rate, signed-gene count and duplicates against the SW 900 Tahoe reference):
1. **Dilution boundary (prompt only, validated sampler).** DOK_tahoecal_SW900hybrid at SW 900 shares w = 0.30, 0.35, 0.40, between the known w = 0.25 (cap) and w = 0.50 (EOS). Purpose: measure how much non-DOK identity the Source must carry before the model terminates. Any w that stops is still a contaminated profile, not DOK.
2. **Greedy decoding, temperature = 0.0 (sampling change).** Documented by Google as a supported mode ("0.0 for deterministic greedy decoding"). Run on DOK_lenadj_corr_tahoecal and, as an in-distribution control, anchor_SW_900_tahoe.
3. **Capped-length top-DEG mode (sampling change).** max_tokens = 1,024, the documented setting for "top-ranked DEGs" rather than a full residual prediction. Run DOK_lenadj_corr_tahoecal and anchor_SW_900_tahoe, 3 drugs x 3 draws each, and compare within-drug reproducibility and between-drug specificity of the head gene lists. A cap is not an EOS: the question is only whether the DOK head is reproducible and drug-specific at a rank depth where the decoder is in range.

Any result here is a feasibility signal only. Adoption of any of these for a real DOK or patient readout requires its own pre-registered amendment, including an SW 900 in-distribution check under the identical setting.

## Amendment 6 run note: SW 900 + Hs 766T 32-draw panel (2026-12-04 18:41 EST, Copeland: "Run the quick top-DEG test first, then the SW 900 + Hs 766T panel")

**Label: CONFIRMATORY under Amendment 6 (A6.3, A6.5). Written before any panel generation. This note adds no new criterion; it fixes operational details that Amendment 6 left open.** Backup: PROTOCOL_before_a6_panel_run_note_20261204.md. Working folders: a6_panel/ (prompts, runner, completions, scoring) and exact_truth_hs766t/ (Hs 766T truth). The round-2 exploratory tests (18:00 note) are separate and do not enter any Amendment 6 decision.

**Generation.** Prompts a6_panel/prompts_a6_panel.jsonl (sha256 74eaf8c8…a5a0): SW 900 rows are the verified two_arm/prompts/prompts_anchor_SW_900_tahoe.jsonl 5.0 uM rows unchanged; Hs 766T rows splice baselines_v2 cellsentence/meanglobal_Hs_766T_tahoe_k20_v2 into the identical skeleton (Source ordering np.argsort descending as built in baselines_v2; SW 900's existing Source differs from that rule only in the order of tied values). Runner a6_panel/run_a6_panel.py (sha256 ffe71bb0…1972): validated sampler unchanged, n_predict 8192, 32 fresh draws (0–31) per baseline × drug, seed formula of run_two_arm.py with baseline index 9 (SW 900, as in the existing set) and 10 (Hs 766T), 4 server slots, draw-major order. The existing 4-draw SW 900 set is not merged in.

**Hs 766T exact truth (A6.2), built before scoring and before any Hs 766T completion is read.** Identical to exact_truth/ for SW 900: same 19 treated 5.0 uM wells (Tahoe wells pool all lines), cell line CVCL_0334, plate-matched DMSO_TF from baselines_v2/hs_dmso_cells on the same plates, per-(plate, condition) 50-PC coordinates, balanced k-means k = 20 (remainder dropped), sum raw counts, scale to 1,543, natural log1p, per-plate mean(treated PB) − mean(DMSO PB), equal-weight plate mean. One deviation: the SW 900 build seeded each (plate, condition) partition with Python's salted `hash()`, which is not reproducible across runs; Hs 766T uses crc32 of "plate|condition|method". A random-partition sensitivity is reported.

**Scoring (frozen decoder, amendment6_repro).** Prediction per draw = decoder_np.reconstruct; delta_pred = MDG + residual, averaged over draws. Truth: exact_truth_vectors.npz kmeans__<drug> for SW 900; the Hs 766T equivalent for Hs 766T. Each line is scored against its own truth.
- A6.5.1: the "vector" for CellGemma reversal is the A6.1 prediction delta_pred (MDG + residual); the decoder-residual-only reversal is reported as a secondary. The MDG prior is identical for every drug, so its reversal is one constant and its ranking agreement is undefined; it is recorded as 0 (no ranking information), and CellGemma must be > 0, > that, and > the p95 of the 20,000-permutation shuffled-drug null of the ranking agreement (seed 20261204).
- A6.5.2: as written (median Pearson Δ vs MDG median, and vs p95 of the 20,000-permutation drug-label null of the median matched Pearson Δ).
- A6.5.3: erlotinib and celecoxib CellGemma reversal ranks ≥ 8 of 14.
- A6.5.4: reported (exact-drug and class-level top-1 identification by Pearson Δ against the 14 truths of the same line); it has no pass/fail.
- A line passes A6.5 only if 1–3 all hold. Reported per line; Hs 766T is evaluated only if its truth builds on all 14 drugs.
- Saturation (A6.3): nested draw prefixes 0–7, 0–15, 0–31: median Pearson Δ, the reversal ranking, and Spearman of the prefix ranking vs the 32-draw ranking. Bootstrap over draws: 2,000 resamples per line, seed 20261204, for the median Pearson Δ and each drug's reversal rank.
- If generation stops before 32 draws, the criteria are evaluated on the largest complete draw prefix and the shortfall is stated.
- Cross-line agreement (descriptive): Spearman across the 14 drugs of the SW 900 vs Hs 766T CellGemma reversal scores, and top-3 overlap.

## Amendment 7: BICR6 L1000 head-and-neck arm (2026-12-04 21:55 EST, Copeland: "Ok let's see how it does with BICR6")

**Label: CONFIRMATORY for the question "do CellGemma's drug predictions beat the mean-shift prior and a shuffled-drug null in a head-and-neck line, on the L1000 route?" Written before any BICR6 generation and before any BICR6 prediction, mean-shift score or truth-vs-prior comparison has been computed.** Backup: PROTOCOL_before_amendment7_bicr6_20261204.md. Folder: bicr6/ (new files only). This arm does not alter any Amendment 6 criterion; the A6 panel is not touched and BICR6 generation starts only after the A6 runner has exited and all server slots are idle.

**Line and data.** BICR6 (Cellosaurus CVCL_2314, hypopharyngeal SCC), LINCS 2020 build, plate ASG002_BICR6_24H_X1_B35 (one plate, 24 h): 350 trt_cp wells, 13 DMSO ctl_vehicle wells. Level 3 (log2 quantile-normalized, inferred 12,328-gene space) read by HTTP range from level3/level3_beta_trt_cp_n1805898x12328.gctx and level3/level3_beta_ctl_n188708x12328.gctx.
- Scale (verified, not assumed): the l1000 decoder's mean_delta_global.json lists 11,923 genes in the exact row order of the LINCS GCTX (protein-coding subset), and its BatchNorm running mean for the baseline-expression input is 7.73 (SD 2.74), matching BICR6 Level 3 values of responsive genes (7.64). The technical report Table M.4 gives L1000 no pseudobulk and no depth normalization, DEG threshold |LFC| >= 2.0. So: Level 3 log2 values, no further transform; 42 decoder genes spelled C#orf# match GCTX symbols case-insensitively, all 11,923 map.
- Control/Source: mean of the 13 DMSO wells on the decoder genes (control_BICR6_l1000_level3_dmso13.json). Source = top 1,000 genes by control value (> 0), Mean Global = top 1,000 of max(0, control + l1000 MDG), uppercase symbols, stable sort for ties (Level 3 saturates at 15).
- Truth: treated Level 3 well minus the 13-well DMSO mean, per gene (bicr6_truth_l1000_level3.npz). Single replicate (nsample = 1); this is the main limitation of the arm.

**Prompts** (bicr6/prompts_bicr6.jsonl, sha256 7ba02ee7…0cde2b): card skeleton and preamble verbatim, identical to the A6 skeleton apart from Source/Mean Global/drug fields. Drug name = LINCS cmap_name (lowercase, as in LINCS), SMILES = compoundinfo_beta canonical_smiles, concentration = LINCS pert_idose written "10.0 uM" / "1.11 uM". Dose = the QC-passing dose closest to 5 uM on a log scale (10 uM for 9 primary drugs; 1.11 uM for atorvastatin, whose 10 uM well is absent).
- Primary (10, the candidate-library overlap): afatinib, atorvastatin, calcitriol, erlotinib, gefitinib, palbociclib, panobinostat, selumetinib, trametinib, vorinostat.
- Secondary breadth set: the other 109 QC-passing compounds, one dose each by the same rule. Descriptive only; run only if GPU time remains after the primary arm.

**Generation.** Validated sampler unchanged (temperature 0.7, top_k 64, top_p 0.95, min_p 0, samplers temperature->top_k->top_p, n_predict 8192, stop <turn|>), 4 slots, draw-major, seed = 100000*11 + 100*int(prompt_sha[:4],16) % 1000 + draw.
- Feasibility gate: draw 0 of the 10 primary drugs runs first. If fewer than 8 of 10 stop at EOS, the arm stops and is reported as out of distribution (no 32-draw run). Otherwise draws 1-31 follow (draw 0 is kept as part of the 32).
- Secondary set, if run: 8 draws.

**Scoring** (bicr6/score_bicr6.py: a copy of a6_panel/score_a6_panel.py logic with the l1000 decoder, numpy re-implementation identical in form to cellgemma_lit/decoder_np.py). Per draw: decoder residual; delta_pred = l1000 MDG + mean residual over draws. Gene space: all 11,923 decoder genes.
- B1 (Pearson): median over the 10 primary drugs of Pearson(delta_pred, truth) must exceed the median of Pearson(MDG, truth) AND the p95 of a 20,000-permutation shuffled-drug null (median of Pearson(delta_pred[d], truth[perm(d)]), seed 20261204).
- B2 (ranking agreement): reversal score = -Spearman(vector, progression signature direction) on the signature genes present in the l1000 gene space (two_arm/inputs/progression_signature.csv, as in A6.5.1). Spearman across the 10 drugs between CellGemma reversal and truth reversal must be > 0 and > p95 of a 20,000-permutation null. The MDG prior is constant across drugs, so its ranking agreement is recorded as 0.
- PASS = B1 and B2. No known-failure criterion (A6.5.3) is used here, because erlotinib/afatinib/gefitinib act on EGFR-driven HNSCC and their effect in a cancer line is expected, not a failure.
- Reported, no pass/fail: per-drug Pearson CellGemma vs MDG and count of drugs where CellGemma > MDG; residual Pearson Pearson(delta_pred - MDG, truth - MDG); top-1 identification of each drug's own truth among the 10; saturation at 8/16/32 draws; 2,000-resample bootstrap over draws; EOS rate and token counts.
- Noise context, reported with the result: cross-dose truth agreement (Pearson of the 1.11 uM vs 10 uM truth for the same drug) and DMSO leave-one-out well-to-well noise, as a rough ceiling on what single-replicate L1000 truth allows.
- Comparison with SW 900 Tahoe (A6) is descriptive only: different assay, decoder, gene space and replicate depth.
- Prior expectation stated now: BICR6 is not in the GEO Phase I/II L1000 cell tables (GSE92742/GSE70138, the training sources named in the report), so this is most likely the card's "L1000 Unseen Cell Line" regime, where the card reports CellGemma 0.15 vs mean shift 0.13.

## Exploratory note: oral-identity termination diagnostic (2026-12-04 22:03 EST, Copeland: "Yes" to running real 10x oral epithelium as Source)

**Label: EXPLORATORY / DIAGNOSTIC. Not part of any confirmatory amendment; changes no A6 or A7 criterion. Written after the Source profiles and their composition stats were built, before any generation on them.** Backup: PROTOCOL_before_oral_identity_note_20261204.md. Folder: oral_identity_test/ (new files only). Generation starts only after the A6 runner has exited and all 4 server slots are idle; server settings unchanged.

**Question.** Why DOK/patient Sources cap: (A) the model knows oral identity but its drug fine-tune never started from oral tissue; (B) our bulk-to-single-cell DOK conversion is the problem; (C) termination is unrelated to identity familiarity (Hs 766T caps ~70% in A6).

**Profiles** (oral_identity_test/build_profiles.py; Tahoe-control convention: raw UMI counts, k=20 random groups within donor, seed 20261204, remainder dropped, summed, mapped by Ensembl ID via Tahoe gene_metadata to the 19,720 decoder genes, scaled to 1,543, log1p; Source = top 1,000 > 0; Mean Global = top 1,000 of max(0, control + tahoe MDG)):
- Oral: TS_tongue_basal (Tabula Sapiens 10x 3' v3, 5,860 cells, 3 donors); TS_tongue_squamous (5,720 cells, 4 donors); gingiva_keratinocyte_normal (Periodontitis meta-atlas, 10x 3' v3 normal, 2,480 cells, 5 donors); GSE211630_normal_epi (GSM6481637 normal mucosa, 120 epithelial cells, 1 donor, symbol-only file bridged via map_symbols_181919; only 6,893 Tahoe genes covered, weakest profile).
- Non-oral 10x tissue controls: TS_lung_basal (3,780 cells), TS_lung_AT2 (10,800 cells), skin_epidermis_keratinocyte (4,540 cells, non-oral squamous).
- Positive control: SW900_tahoe, the exact verified A6 SW 900 prompts.
- Prompts: oral_identity_test/prompts_oral_identity.jsonl (sha256 b5731756…93d74dc), skeleton byte-identical to the SW 900 Tahoe prompts. Drugs: Celecoxib and Rapamycin, 5.0 uM. Draws 0-2 each (8 profiles x 2 drugs x 3 = 48 generations).
- Composition already computed (source_composition.csv): all tissue Sources have nearest-Tahoe-line Kendall tau 0.17-0.28 (SW 900 positive control's nearest other line: 0.39) and 13-31% ribosomal count share vs 2% in SW 900 Tahoe.

**Generation.** Validated sampler unchanged (temperature 0.7, top_k 64, top_p 0.95, min_p 0, samplers temperature->top_k->top_p, n_predict 8192, stop <turn|>), 4 workers, dok_fix/run_diag.py logic, seed index 31.

**Read-out (descriptive).** Per profile: EOS rate, tokens, signed gene count, duplicate count, vs SW900_tahoe. Interpretation fixed now:
- Real oral Sources mostly stop (>= 4/6 EOS) -> supports B (our DOK reconstruction is the problem); oral cells are usable without fine-tuning.
- Oral Sources cap but SW 900 stops -> against B. If non-oral tissues also cap -> "any primary tissue Source caps" (consistent with the Tahoe-resemblance finding, tau >= 0.43); oral is not special, and A in its narrow form is not distinguishable from a general tissue-vs-cell-line gap. If non-oral tissues stop but oral caps -> oral-specific gap (A).
- C is assessed from whether termination tracks nearest-Tahoe tau across all profiles, together with the A6 Hs 766T cap rate.

## Amendment 8: decoder-fix validation against our own exact truth (2026-12-04 22:11 EST, Copeland: "Ok make the necessary changes from this new information")

Three externally reported CellGemma inference issues (HF discussion google/cellgemma-e4b#9; repos dsugurtuna/cellgemma-chemistry-bench and antoine-olivier/cellgemma-xray) are to be validated against OUR OWN exact SW 900 truth and adopted only if measurably helpful. We take no claim on the forum's authority; every adoption decision is made on our numbers. All new work lands under /workspace/clinical-cellgemma/decoder_fix/ and in new files only; no existing file is altered, and the running A6 panel and its results are untouched.

**The three claims.**
1. 8,192-token caps without EOS are common IN-distribution (published: 15.1% tahoe, 21.8% norman, 29.3% emeraldbay across 772 bf16 runs). Bears on our "DOK caps because out-of-distribution" story; we also see Hs 766T (a Tahoe training line) capping heavily tonight.
2. The Stage-2 ExpressionDecoder inverts signs even on clean-EOS runs (published: 50.8% of +GENE decode <0, 31.9% of -GENE decode >0; worst on parse/tisch, bulk l1000 the exception). Proposed fix: first-mention deduplication + directional sign clamp (+GENE>=0, -GENE<=0), reported to lift held-out Norman 2019 Pearson delta 0.5430->0.5822 and DE Spearman 0.6848->0.7574. Also: the model-card reconstruct() overwrote early +GENE with late -GENE in 143/601 natural-EOS runs (this exact overwrite is present in our cellgemma_lit/decoder_np.py: rv[idxs]=... assigns duplicates last-write-wins).
3. SMILES format changes predictions silently (Kekule vs RDKit canonical aromatic: within-format cosine 0.726 vs cross-format 0.276; random atom order drops Top-1 16/16 -> 3/16; name-only 0/16). Our panel prompts and drug_library/candidates.csv use Kekule SMILES (29/50 contain "C1=C").

**Test A (claim 2, offline, no GPU) — decisive internal check.** Take our existing SW 900 Tahoe-control completions that reproduce the frozen numbers (two_arm/results/sw900_tahoe_baseline/completions_sw900_tahoe_baseline.jsonl, the same file amendment6_repro scores) and score them four ways against exact_truth/exact_truth_vectors.npz:
  (i) frozen definition as-is (decoder_np.reconstruct, last-write-wins on duplicates, no clamp);
  (ii) + first-mention deduplication (each gene scored only at its first occurrence across the whole output, dropping later + or - mentions of the same gene);
  (iii) + directional sign clamp (+GENE residual >= 0, -GENE residual <= 0);
  (iv) + both.
Report per-drug and median-over-14 Pearson delta (pearson of predicted delta = MDG + residual vs truth delta) and DE Spearman (Spearman of predicted vs truth delta over all Tahoe-vocab genes, and over the top-200 genes by |truth delta|). Separately quantify directly: across our own +GENE tokens, what fraction decode to a negative residual under the tahoe decoder (and -GENE -> positive), to confirm/deny the inversion mechanism on our data.

**Test E (claim 1, offline).** Compute our own cap rate (stop_type != eos / all draws) per baseline across every completion file we have (SW 900 Tahoe, Hs 766T, DOK variants, hybrids, oral-identity, etc.) and compare with the published in-distribution rates. State plainly whether DOK's cap rate is anomalous or merely high-normal.

**Test C (claim 3, GPU, after the A6 panel finishes and slots are idle).** Canonicalize all 14 panel drugs' SMILES with RDKit (Chem.MolToSmiles(Chem.MolFromSmiles(s), isomericSmiles=True, canonical=True)), rebuild prompts into a new file, run SW 900 with a few draws/drug, score against exact truth, and compare to the Kekule results already in hand. Also report which format Tahoe's own drug_metadata.parquet uses (cellgemma_lit/drug_metadata.parquet has a canonical_smiles column), since matching the training format may beat the RDKit ideal.

**Adoption rules (fixed before looking at A/C results of the new scorers).**
- Dedup+clamp (and any of its sub-components) becomes the primary scoring definition going forward ONLY IF it raises the median-over-14 Pearson delta against exact SW 900 truth versus the frozen definition (tie or regression -> keep frozen). If adopted, the new reproduction constants (median Pearson delta and MDG under the new definition) are recorded here and the pipeline is re-frozen on them going forward. The existing frozen constant (median Pearson delta 0.45665, MDG 0.38224) and all existing result files stay as-is; nothing is retroactively rescored in place.
- The SMILES format (Kekule vs RDKit-canonical vs Tahoe-training format) that wins on median Pearson delta against exact SW 900 truth by a margin beyond draw-to-draw noise becomes the format for future prompt builders. If differences are within noise, keep the current Kekule prompts (which already produced the validated 0.45665) and note that no change is warranted.
- The running A6 panel is NOT altered or rescored mid-flight; adopting a new scorer means rescoring the finished panel into NEW files alongside the frozen scoring, clearly labeled, and reporting both.

**Honesty note on ordering.** This amendment is written before running the four-way scorer of Test A and before Test C. However, the frozen baseline number for definition (i) is already known (median Pearson delta 0.45665, reproduced in amendment6_repro and scorer_check_existing4draw), so the "as-is" arm's value is not blind; only the three fixed-scorer arms (ii)-(iv) and the SMILES comparison are evaluated for the first time here. The cap-rate numbers of Test E are computed from existing completion files and were not pre-inspected for this purpose.

## Amendment 7a: BICR6 arm SMILES format and secondary scorer (2026-12-04 22:41 EST, Copeland: "Ok make the necessary changes from this new information"; parent instruction to use RDKit canonical aromatic SMILES for the BICR6 arm)

**Label: CONFIRMATORY amendment to Amendment 7, written before any BICR6 generation (no completions_bicr6* file exists) and before any BICR6 prediction or prior-vs-truth score has been computed.** Backup: PROTOCOL_before_amendment7a_bicr6_rdkit_20261204.md. Everything in Amendment 7 stands except the following.
- **SMILES.** Prompts are bicr6/prompts_bicr6_rdkit.jsonl (sha256 54ae755d…b0d21d, built by bicr6/build_prompts_rdkit.py): byte-identical to prompts_bicr6.jsonl except the `Drug SMILES:` line, rewritten as RDKit 2026.09.3 `MolToSmiles(MolFromSmiles(s), isomericSmiles=True, canonical=True)` (canonical aromatic). Recorded format facts: LINCS compoundinfo_beta canonical_smiles is already aromatic (lowercase) for ~94% of compounds but is NOT RDKit atom order; for the 10 primary drugs it equals RDKit canonical for 3 (afatinib, gefitinib, panobinostat) and differs in atom order/ring-closure numbering for 7. Tahoe's own drug_metadata uses Kekule PubChem SMILES (Amendment 8 Test C). prompt_sha (and therefore seeds, by the A7 formula) change for the 7 rewritten prompts. Completions go to bicr6/completions_bicr6_rdkit.jsonl.
- **Feasibility gate** as A7 (draw 0 of the 10 primary drugs first; fewer than 8/10 EOS -> stop, report as out of distribution).
- **Scoring.** Primary = A7 as written (card-form reconstruct, last-write-wins, no clamp; bicr6/score_bicr6.py logic). Secondary, reported alongside with no pass/fail: Amendment 8 first-mention dedup + directional sign clamp applied to the l1000 decoder. Rationale for keeping the A7 form primary: the A8 adoption was validated on the tahoe decoder only, and the external report says l1000 is the decoder least affected by sign inversion; the fraction of our BICR6 +GENE tokens decoding negative is reported.
- Added descriptive outputs: rank agreement = Spearman of predicted vs truth delta over all 11,923 genes per drug, and over the top-200 |truth| genes; median over drugs.


## EXPLORATORY note: ribosomal / mitochondrial depletion of real-tissue Source profiles (2026-12-04 23:08 EST, Copeland: "Can we just remove the ribosome genes?")

**Label: EXPLORATORY, not confirmatory; written before any ribo_depletion_test prompt is generated or run.** Backup: PROTOCOL_before_ribo_depletion_note_20261204.md. All work in /workspace/clinical-cellgemma/ribo_depletion_test/ (new folder, new files only; no existing file altered). No frozen scorer, panel result or amendment is touched.

**Question.** The oral-identity diagnostic found every real 10x tissue Source (oral and non-oral) caps (41/42 draws) while SW 900 stops cleanly (6/6); tissue has 13-31% ribosomal / 4-9% MT counts vs Tahoe 2% / 1%. Does removing or down-weighting those genes make tissue Sources stop? Prior negative: DOK (bulk-derived) with ribo cut to ~40 and Tahoe-like gene length still capped (dok_fix/, 17:12 EST note). This was never tried on genuine 10x tissue or with MT removed simultaneously.

**Profiles.** TS_tongue_basal, TS_tongue_squamous, gingiva_keratinocyte_normal (oral), skin_epidermis_keratinocyte (non-oral control), taken from oral_identity_test/control_*.json (linear = expm1, exactly the depth-1,543 values). Variants: (a) ribo removed (RPL*/RPS* with digit, RPLP*, RPSA; MRPL/MRPS NOT removed, only counted and reported); (b) MT-* removed; (c) both removed; (d) both down-weighted to the Tahoe median share (computed from the 50 Tahoe DMSO lines) with all genes kept. After each edit: renormalise linear total to 1,543, log1p; Source = top 1,000 >0; Mean Global = top 1,000 of max(0, control+MDG), with removed genes also excluded from the Mean Global list (removed entirely). Prompt skeleton byte-identical to the SW 900 Tahoe celecoxib/rapamycin 5 uM prompts used in oral_identity_test.

**Run.** 2 drugs (Celecoxib, Rapamycin) x 3 draws (0-2) x 16 variants + anchor_SW_900_tahoe control in the same batch = 102 generations, validated sampler (temp 0.7, top_k 64, top_p 0.95, min_p 0, stop <turn|>, max 8192), seed index 32, same seed formula as run_oral_identity.py. PC AUICope, workers=2 (BICR6 job is using the other slots), no mid-run changes.

**Pre-fixed read-out (descriptive; fixed now).** Per variant: stop=eos rate, median signed genes, duplicate-gene count. A variant "reaches EOS" if >=1 of 6 draws is eos; a variant "works" only if >=4/6 draws are eos AND the control SW 900 stops (>=5/6) in the same batch. Composition stats reported per variant with the same definitions as source_composition.csv (ribo in top 1,000, MT share, top-100 median gene length, nearest-Tahoe-line Kendall tau), plus a like-for-like tau against the 50 Tahoe Sources with the same genes removed. Identity criteria (applied only if a variant reaches EOS): the variant Source must remain closer (Kendall tau on shared genes, and Jaccard of top-1,000) to its OWN origin tissue profile processed identically than to the other tissue profiles, and retain tissue-specific markers (KRT5/14/13/4, KRT1/10 for skin, etc.); a variant that stops but loses identity is NOT counted as a fix. If any variant works, follow-up: same transform applied to the DOK variants (dok_readiness/baselines) and patient profiles (baselines_v2), 3 draws each. Any positive result is exploratory and must be replicated in a pre-registered confirmatory run before use in the screen.

## Amendment 7b: BICR6 SMILES format decided by head-to-head measurement (2026-12-04 23:35 EST, parent instruction: "settle this before the main run ... treat the question as settled by that measurement, not by either prior argument")

**Label: CONFIRMATORY for the narrow question "which SMILES string format gives better BICR6 L1000 predictions against measured truth?". Written before any BICR6 score of any kind has been computed (no bicr6 results/ directory exists; only completion text exists) and before the LINCS-native generation starts.** Backup: PROTOCOL_before_amendment7b_smiles_headtohead_20261204.md. Amendment 7 and 7a stand except that 7a's choice of RDKit canonical aromatic SMILES is no longer asserted a priori; it becomes one of two measured arms.

**Rationale.** Amendment 8 Test C established, for the Tahoe arm, that the correct principle is to MATCH THE TRAINING SOURCE: Tahoe's own drug_metadata SMILES are Kekule and byte-identical to the strings already in use, so matching beat canonicalising. By the same principle the L1000 arm should arguably use LINCS compoundinfo_beta canonical_smiles, which is the string that accompanied the L1000 training data. Amendment 7a argued the opposite (RDKit canonical). Neither argument is evidence, so both are run.

**Arms (identical in every other byte).**
- LINCS-native: prompts_bicr6.jsonl (Amendment 7 as originally written), completions_bicr6_lincs_native.jsonl.
- RDKit canonical: prompts_bicr6_rdkit.jsonl (Amendment 7a), completions_bicr6_rdkit.jsonl (already generating at the time of writing; its draws 0-23 exist, unscored).
- Same 10 primary drugs, same doses, same sampler, same seed formula (seeds necessarily differ between arms because prompt_sha enters the seed; 3 of 10 prompts are byte-identical between arms and therefore share seeds and, deterministically, completions).
- Target 32 draws per drug per arm; if GPU time runs short, both arms are truncated to the SAME number of complete draws and that number is reported.

**Decision rule, fixed now.** The winning format is the one with the higher median-over-10-drugs Pearson(delta_pred, truth) under the Amendment 7 PRIMARY scorer (card-form reconstruct, no dedup, no clamp), at the common draw count. Ties (|difference| < 0.005) resolve in favour of LINCS-native, by the Test C matching principle. Secondary comparisons reported but not decisive: median residual Pearson, rank agreement, exact-top1 count, stop=eos rate, and a 2,000-resample bootstrap of the per-drug Pearson difference (paired by drug, seed 20261204). The A7 pass/fail criteria B1/B2 are evaluated on the WINNING arm only; the losing arm's numbers are reported as descriptive.

**Scoring code.** score_bicr6.py (reads prompts_bicr6.jsonl) for the LINCS-native arm, score_bicr6_rdkit.py (identical but reads prompts_bicr6_rdkit.jsonl) for the RDKit arm; both frozen before any result was seen. Secondary dedup+clamp and the l1000 sign-inversion fraction via score_bicr6_secondary.py on both arms (drug/dose/sig mapping is identical across the two prompt files, so the same script is valid for either completions file).

**Closing note on the ribo/MT depletion test (2026-12-04 23:53 EST).** Run cancelled by Copeland at 43/102 generations (no draw 2; DOK/patient follow-up not run). Result: oral tissue 1/31 EOS across variants a-d, skin 3/8, SW 900 anchor 4/4; no variant met the pre-fixed "works" bar (>=4/6 EOS). Ribo/MT removal does not fix tissue capping. Report: ribo_depletion_test/REPORT.md.

## EXPLORATORY note: tissue-to-culture transform diagnostic (pseudobulk / requantify / renormalize) (2026-12-05 00:05 EST, Copeland: "Ok start working on the pseudonym [pseudobulk], prequalify [requantify], renormalize")

**Label: EXPLORATORY / DIAGNOSTIC, not confirmatory. Written after the variant profiles, prompts and composition stats were built, before ANY generation on them.** Changes no A6/A7/A8 criterion and does not reopen A6 scoring or any frozen scorer. Backup: PROTOCOL_before_tissue_culture_transform_note_20261205.md. Folder: tissue_culture_transform/ (new files only).

**Question.** Real 10x tissue Sources cap at 8,192 tokens while SW 900 Tahoe stops; ribo/MT removal did not fix it. Does transforming a tissue profile toward Tahoe cultured-cell statistics (density/aggregation, platform requantification, intensity-curve shape) restore EOS while keeping tissue identity?

**Structural fact stated up front.** The prompt carries only gene NAMES in rank order (Source top 1,000; Mean Global top 1,000 of max(0, ctrl+MDG)). Any rank-preserving rescaling leaves the Source byte-identical; it can reach the model only through Mean Global. renorm_curve is therefore a Mean-Global-only test of the "flat intensity curve" hypothesis.

**Profiles** (TS_tongue_basal, TS_tongue_squamous, gingiva_keratinocyte_normal, skin_epidermis_keratinocyte; cells re-pulled from CELLxGENE Census 2025-11-08 with the oral_identity_test selections, pooled re-build reproduces oral_identity_test/control_*.json exactly, max |diff| 0). All variants: linear total 1,543 over 19,720 Tahoe genes, log1p, same Source/Mean Global code; prompt skeleton byte-identical to the SW 900 Tahoe Celecoxib/Rapamycin 5.0 uM prompts.
- pb_k10, pb_k50: ONE random pseudobulk of 10 / 50 cells from the largest donor (seed 20261204), instead of all cells (Tahoe training format is single k=20 pseudobulks).
- requant_len: platform requantification by gene length only: linear x exp(f(length)), f = 40-bin median log-ratio (Tahoe 50-line DMSO median / 7-tissue median; ribo/MT excluded from the fit; Spearman(log-ratio, log length) = 0.42; f spans -1.13 at 1.1 kb to +1.21 at 19.6 kb). No gene-specific factor, no SW 900 genes inserted.
- renorm_curve: rank-preserving quantile map onto the SW 900 Tahoe pooled log curve (Source unchanged).
- combo: requant_len, then ribo and MT linear shares set to Tahoe 50-line medians, then renorm_curve. Chosen over pseudobulk+renormalize because renormalize alone cannot change the Source, and pseudobulk (k10/k50) moves no composition stat toward SW 900 (see variant_composition.csv).
- Anchors in the same batch: anchor_SW_900_tahoe (exact verified A6 prompts) and SW900_k20single (one k=20 SW 900 DMSO pseudobulk, format control for the pb variants).
- Prompts: tissue_culture_transform/prompts_tissue_culture.jsonl, 44 prompts (22 baselines x 2 drugs), sha256 8b8a7e71…85e81cf6.

**Composition already computed (before generation).** No transformed tissue Source reaches the dok_fix EOS signature (nearest-Tahoe-line Kendall tau >= 0.43 with a clear lead): all 20 variants have nearest tau 0.17-0.28 (SW 900 pooled 0.847, SW900_k20single 0.521). requant_len raises top-100 median gene length 2.3-2.9 kb -> 3.8-3.9 kb; combo -> 4.3-6.6 kb with ribo-in-top-1000 43-53 (SW 900: 7.7 kb, 40). Identity retained for all 20 (closest original by Jaccard and Kendall = own tissue; 7-10/10 markers in top 1,000).
**Prior prediction, fixed now:** from the dok_fix rule (EOS only when tau >= 0.43), every tissue variant is expected to cap; a stop on any variant would contradict that rule.

**Generation.** Validated sampler unchanged (temp 0.7, top_k 64, top_p 0.95, min_p 0, samplers temperature->top_k->top_p, n_predict 8192, stop <turn|>), runner = copy of ribo_depletion_test/run_ribo_depletion.py (logic unchanged), seed index 41 (unused; prior 28/31/32), seed = 100000*41 + 100*int(prompt_sha[:4],16) % 1000 + draw, draws 0-2, draw-major order: 22 x 2 x 3 = 132 generations. PC AUICope, --workers 2, sharing the server with the running BICR6 LINCS-native job (not stopped or altered). If cancelled early, results are reported at the last complete draw.

**Pre-fixed read-out (descriptive).** Per baseline x variant x drug: stop=eos vs limit, tokens, signed genes, duplicate genes. A variant "reaches EOS" if >= 1/6 draws stop; it "works" only if >= 4/6 stop AND anchor_SW_900_tahoe >= 5/6 in the same batch AND identity is retained (closest-original by Jaccard and Kendall = own tissue, and >= 7/10 tissue markers in the top 1,000). Comparators: SW 900 anchor in this batch, and the untreated originals from oral_identity_test (0/6 each for these four). If SW900_k20single caps while pooled SW 900 stops, pb_k10/k50 caps are uninterpretable as tissue effects. Composition after transform reported (variant_composition.csv) plus nearest-Tahoe-line tau of each Source. A positive result is exploratory only; use in CGP-6 (patient arm) would need its own pre-registered amendment with SW 900 and a held-out tissue replicated under the same transform.

## Amendment 9: BICR6 FULL-PLATE reversal-ranking test (C1-FP) (2026-12-05 01:05 EST, Copeland: "Do the first task")

**Label: CONFIRMATORY for the single question "can CellGemma's output rank drugs the way measured L1000 data ranks
them, on the progression-signature reversal axis, with enough compounds to be decisive?" Written BEFORE any full-plate
generation (no completions file for the 109 secondary compounds exists) and BEFORE any reversal score of any kind has
been computed for those compounds.** Backup: PROTOCOL_before_amendment9_bicr6_fullplate_20261205.md. Nothing in
Amendments 1-8 is revised, withdrawn or re-scored. Every previously reported verdict (A6 SW 900 FAIL, A6 Hs 766T FAIL,
A7 BICR6 FAIL with B1 pass / B2 fail) stands exactly as published. This amendment adds a new, better-powered test; it
does not reinterpret the old one. Folder: bicr6/fullplate/ (new files only).

**Motivation (RANKING_GATE_AUDIT.md, 2026-12-05 00:47 EST).** The ranking gate has no bug and its null is the standard
exact permutation null of Spearman's rho. Its problem is power: at n = 10 drugs it detects a true rho = 0.5 only 39% of
the time, and BICR6's 0.418 has exact p = 0.116 with CI -0.32 to 0.84. At n ~ 110 a true rho = 0.4 is detected ~99% of
the time (0.87 at n = 50). The audit also recorded a post hoc specification sensitivity (residual-only scoring gave
0.794 on BICR6 but 0.04 on SW 900 and -0.53 on Hs 766T) which must be resolved by advance declaration, not by choice
after the fact. Both are addressed below.

### A9.1 Compound set and QC filter (fixed now)
- Plate ASG002_BICR6_24H_X1_B35, 24 h, LINCS 2020 build, Level 3 log2 Q2NORM, l1000 decoder, 11,923 genes. Identical
  data, control (13-well DMSO mean), Source / Mean Global construction and truth definition as Amendment 7.
- **All 119 QC-passing (`qc_pass = 1`) trt_cp compounds on the plate**: the 10 A7 primary compounds plus the 109
  "secondary breadth" compounds already enumerated in prompts_bicr6_rdkit.jsonl. One well per compound, at the
  A7 dose rule (the QC-passing dose nearest 5 uM on a log scale): 98 at 10 uM, 13 at 1.11 uM, 4 at 0.12 uM,
  2 at 20 uM, 1 at 6.66 uM, 1 at 12.5 uM. n = 119 >= the 50-compound floor set by the parent brief; no scale-down is
  needed, so no reduced set is pre-registered other than the truncation rule in A9.7.
- Truth exists for all 119 sig_ids in bicr6_truth_l1000_level3.npz (checked, 350 wells available). No compound is
  dropped after scoring for any reason; the set is frozen here.

### A9.2 Prompts (frozen, verified before generation)
- File: bicr6/prompts_bicr6_rdkit.jsonl, sha256 **54ae755deb753babf057d55a81244f326d4ffe6d5db925b0277668c942b0d21d**
  (identical on the box and on AUICope; built by bicr6/build_prompts_rdkit.py under Amendment 7a).
- RDKit canonical aromatic SMILES, per Amendment 7b's measured head-to-head decision (median Pearson 0.262 vs 0.241).
- Verified now: all 119 prompts are byte-identical outside the three drug lines (`Drug name:`, `Drug SMILES:`,
  `Concentration:`); same card skeleton, same Source, same Mean Global as the 10 verified A7 prompts. All 119 SMILES
  are non-empty and RDKit-parsed. Concatenated-prompt sha256 (all 119) **bd094aac6e9fc8eb692c8a96356e73630c43ebf1107ed0c4cbc6c80c3d4586a0**;
  secondary-109 only **8fa6ec140cbd7c36651368cf31c1dddea1569bab07ca0c6afa179279a7a8d384**.

### A9.3 Draws per compound: 16 (justified by the draw-noise analysis, computed before generation)
Prediction-only split-half reliability of the across-drug predicted reversal ranking, from the existing 10-drug x
32-draw RDKit set (bicr6/fullplate/draw_reliability.csv, 200 random half-splits per point, no truth used):

| draws per half | primary (MDG+res) | residual-only | magnitude |
|---|---|---|---|
| 2 | 0.695 | 0.758 | 0.794 |
| 4 | 0.782 | 0.782 | 0.867 |
| 8 | **0.855** | 0.861 | 0.915 |
| 16 | 0.915 | 0.903 | 0.952 |

At 8-vs-8 the split-half is 0.855, i.e. Spearman-Brown reliability **0.92 for a 16-draw mean** (attenuation factor
sqrt(0.92) = 0.96, a ~4% haircut on any true correlation). Going to 32 draws would buy ~2% more at twice the GPU cost
and halve the number of compounds we can afford; more compounds is worth far more than more draws, because n drives
power and 16 draws already sits near the reliability ceiling. **Decision: 16 draws per compound, draws 0-15.**
- The 10 A7 primary compounds are NOT re-generated: their draws 0-15 in completions_bicr6_rdkit.jsonl come from these
  exact prompts under the same sampler and the same A7 seed formula, so they are the same random variable. All 119
  compounds are scored at exactly 16 draws (no mixing of 32-draw and 16-draw means).
- Generation for the 109 new compounds: bicr6/run_bicr6.py unchanged (sha256 082FA67C…A65B6 on AUICope),
  `--prompts prompts_bicr6_rdkit.jsonl --tier secondary --draws 16 --workers <free slots> --out completions_bicr6_fullplate.jsonl`,
  seed index 11, seed = 100000*11 + 100*int(prompt_sha[:4],16) % 1000 + draw, draw-major order so any stop leaves a
  complete draw prefix. Sampler unchanged and validated: temperature 0.7, top_k 64, top_p 0.95, min_p 0, samplers
  temperature->top_k->top_p, n_predict 8192, stop `<turn|>`, cache_prompt. Starts only after the running
  tissue_culture_transform job (PID 29588) exits; that job is not killed or altered.

### A9.4 Scoring vectors: PRIMARY and SECONDARY named in advance
- **PRIMARY: `delta_pred = MDG + mean_over_16_draws(decoder residual)`.** This is the Amendment 7 / A6.5.1 vector,
  unchanged. It is primary for continuity with every previously reported arm, not because it scored better anywhere.
- **SECONDARY: `residual_only = mean_over_16_draws(decoder residual)`,** scored against the same measured truth. This
  is the specification that gave 0.794 post hoc on the 10 BICR6 drugs and collapsed on SW 900 (0.04) and Hs 766T
  (-0.53). It is reported in full and is **explicitly not** eligible to be called the result of this test. Declaring
  it secondary now is the point: if the primary fails and the secondary passes, that is reported as a specification-
  dependent, unconfirmed hint, exactly as the audit demanded.
- A third variant, residual-only predictions vs `truth - MDG`, is reported as descriptive only.
- Truth vector per compound: the compound's Level 3 well minus the 13-well DMSO mean (unchanged from A7).
- Reversal score (unchanged): `rev(v) = -SpearmanR(v[S], direction[S])` over the 521 progression-signature genes
  present in the l1000 space (two_arm/inputs/progression_signature.csv, 892 genes, 274 up).

### A9.5 The statistic, the null, and the pass rule (C1-FP)
- **Statistic:** `agree = SpearmanR over the 119 compounds( rev(delta_pred_c), rev(truth_c) )`.
- **Null:** exact permutation null of Spearman's rho, 20,000 random permutations of the compound labels of the truth
  reversals against the same predicted reversals, seed 20261204, identical code form to score_bicr6_rdkit.py.
  Threshold = the 95th percentile of that null (at n = 119 this is ~0.15). The exact permutation p-value is reported.
- **C1-FP PASSES only if ALL of the following hold:**
  1. `agree > 0` and `agree > p95(null)` on the PRIMARY vector;
  2. `agree` exceeds the magnitude-only comparator of A9.6 (strictly, with the paired bootstrap of the difference reported);
  3. the oracle of A9.7 clears the same bar (validity precondition);
  4. the lower bound of the drug-level bootstrap CI (A9.8) is > 0.
  Any other combination is a FAIL of C1-FP, reported with its components. "Primary fails, secondary passes" is a FAIL.

### A9.6 Required magnitude-only comparator
Measured reversal partly tracks plain effect size (Spearman of truth reversal with truth SD: 0.39 over 328 BICR6 wells,
0.53 over the A7 10 drugs), so a model could "rank drugs" merely by knowing which perturbations are big.
- Comparator M1: rank compounds by `||mean residual||_2` (predicted effect magnitude, no signature projection).
- Comparator M2: rank compounds by the SD of `delta_pred` over the 11,923 genes.
- Comparator M3 (truth-side confound, descriptive): Spearman of rev(truth) with SD(truth).
- Each comparator's Spearman against rev(truth) is computed exactly like the main statistic. **CellGemma's primary
  agreement must be strictly greater than both M1 and M2**, and the paired difference (same 119 compounds,
  10,000-resample drug-level bootstrap, seed 20261205) is reported with its CI. A primary agreement that is
  significant against the permutation null but not above M1/M2 is reported as "ranks by effect size, not biology".

### A9.7 Oracle / noise ceiling (validity precondition) and the GPU truncation rule
- **Cross-dose oracle, n = 112.** 112 of the 119 compounds have at least one other QC-passing dose on the plate. For
  each, the alternate dose nearest the scored dose on a log scale is taken as an independent measurement of the same
  compound. Oracle = Spearman over those 112 compounds between rev(truth at the scored dose) and rev(truth at the
  alternate dose), against the same 20,000-permutation null at n = 112. The 7 compounds with a single dose
  (atorvastatin, BRD-K76674262, YM-155, anguidine, bortezomib, emetine, epirubicin) are excluded from the oracle only,
  never from the main test.
- Also reported, context only: the DMSO leave-one-out simulated-replicate oracle (as in the audit; optimistic, it
  treats the observed well as signal) and a "mean of all other QC-passing doses" oracle on the same 112 compounds.
  The cross-dose oracle is pessimistic by construction (a 10x lower dose is a weaker, partly different condition), so
  failing it does not prove the axis is noise; it does mean the measured data cannot demonstrate its own ranking.
- **Validity precondition, fixed now:** C1-FP counts as a real test of the model only if the cross-dose oracle is
  positive and clears its own p95 bar. If the oracle fails, the measured truth cannot rank itself at n = 112 and the
  whole axis is declared unmeasurable at single-replicate L1000 depth; the CellGemma result is then reported as
  DESCRIPTIVE ONLY, with no pass or fail, and no claim either way about the model's ranking ability.
- **GPU truncation rule:** generation runs draw-major. If 16 draws of all 109 new compounds are not complete by
  09:00 EST on 2026-12-05, generation stops and the largest complete draw prefix is scored for ALL 119 compounds, with
  that draw count reported. A prefix of **>= 8 draws** is acceptable (split-half 0.782 at 4-vs-4, Spearman-Brown 0.88).
  Below 8 complete draws the run is reported as incomplete and descriptive only. The compound set is never cut below
  119 by preference; if a compound's generations fail outright, it is reported by name and the n is stated.

### A9.8 Uncertainty: drug-level bootstrap, not draw-level
- 10,000 bootstrap resamples **of the 119 compounds** (with replacement, seed 20261205); recompute the Spearman each
  time; percentile 95% CI. This is the headline interval.
- The old draws-only bootstrap (which resamples draws and ignores compound sampling, and which the audit showed
  greatly understates uncertainty) is reported only as a sampling-noise footnote, explicitly labelled as such.
- Also reported: exact permutation p-value; Bonett-Wright Fisher-z CI; the same statistic on the 10 A7 compounds
  alone (to show continuity with the published 0.418, not to re-judge it); and a subsample curve of the agreement at
  n = 10, 20, 50, 80, 119 (median over 200 random subsets) to show how the estimate stabilizes.
- Descriptive secondary read-outs, no pass/fail: EOS rate and token counts for all 119; median Pearson(delta_pred,
  truth) over the 119 vs median Pearson(MDG, truth) over the 119 with its own 20,000-permutation null (this is the A7
  B1 statistic at n = 119, reported for information); per-compound table of rev(pred), rev(truth), Pearson, magnitude.

### A9.9 Prior prediction, fixed now (so the result can surprise us)
Given that the 10-compound estimate was 0.418 with CI -0.32 to 0.84, that EGFR-class compounds returned the generic
prior, and that the predicted reversal spread under the primary vector is compressed relative to truth, the stated
prior expectation is a **primary agreement in the 0.1-0.3 range: clearing the n = 119 null (~0.15) is plausible, but
beating the magnitude comparator is not expected.** A primary agreement >= 0.4 at n = 119 would be a genuine positive
surprise and would make reversal scoring of the 34 candidate compounds defensible. A result at or below 0 would close
the ranking question for CellGemma on L1000.

### A9.10 Frozen code (recorded before generation)
- Scorer

## Amendment 10 (CGP-11): decision on dedup+clamp as the PRIMARY scoring definition, capped-draw handling, and the C1-FP sensitivity check (2026-12-05 07:05 EST, Copeland approved moving forward; "Ok let's do the next steps and then write a paper")

**Label: CONFIRMATORY decision amendment, written BEFORE the three computations it specifies are run (see "What was already known" for the exact boundary).** Backup: PROTOCOL_before_amendment10_cgp11_20261205.md. Nothing in Amendments 1-9 is revised, withdrawn or re-scored. Every published verdict stands exactly as published under the scorer it was published with: A6 SW 900 FAIL, A6 Hs 766T FAIL, A7 BICR6 (B1 pass / B2 fail), **A9 C1-FP PASS under the frozen scorer (primary Spearman 0.2076)**. New work lands only in new files (decoder_fix/, bicr6/fullplate/ new filenames, two_arm/ new backup).

**What was already known when this was written (so the reader can tell blind from non-blind).**
- Amendment 8 Test A (SW 900, 4-draw set, exact truth), median Pearson delta: frozen 0.45665; dedup only 0.45610; clamp only 0.46286; dedup+clamp 0.46287. Mean Pearson 0.415 -> 0.455. DE Spearman top-200 0.647 -> 0.702; all-gene 0.235 -> 0.252. Our tahoe-decoder inversion rate: 46.4% of +GENE tokens decode negative, 25.8% of -GENE decode positive (published 50.8% / 31.9%).
- A6 32-draw panel rescored with dedup+clamp (a6_panel/scores_32draw_dedup_clamp/, labelled SECONDARY): SW 900 median Pearson 0.4777 -> 0.4860, ranking agreement 0.235 -> 0.266; Hs 766T 0.336 -> 0.366 (still below its MDG 0.390), ranking agreement -0.288 -> -0.165. **Known downside: under clamping Erlotinib moved from reversal rank 13 to rank 1 of 14 on SW 900 and the pre-registered A6 criterion C3 (Erlotinib and Celecoxib both rank >= 8) flipped from pass to fail.** Erlotinib's SW 900 cap rate is 75% (24/32 draws hit 8,192 tokens without EOS); its 32-draw Pearson delta is -0.020 (frozen). Both A6 verdicts remain FAIL under either scorer.
- Not yet known to the author of this amendment: any effect of the clamp on the 119-compound C1-FP statistics; the per-drug paired improvement counts; the capped-draw sensitivity results; the new reproduction constants to full precision.

**Decision 1: adopt, for the TAHOE decoder (rule fixed in A8, met).** The A8 rule was: adopt dedup+clamp as primary iff it raises the median-over-14 Pearson delta vs exact SW 900 truth. It does so on the 4-draw reproduction set (+0.0062) and on the 32-draw A6 SW 900 panel (+0.0083); it also raised Hs 766T (+0.031). Decision: **ADOPTED for the tahoe decoder, effective for all runs scored after this amendment.** Honest size of the gain: the median Pearson gain is small (0.006-0.008, about 1.5-2%); the mean and the DE-Spearman gains are larger (mean +0.04; top-200 DE Spearman +0.055) because the fix mostly rescues the worst draws. The justification is therefore (a) the pre-registered rule is met, (b) it removes a demonstrated, mechanistically understood decoder artefact (sign inversion reproduced on our data at about 46%/26%, plus last-write-wins overwriting of early +GENE hits) rather than a tuned parameter, (c) it improves every Pearson/Spearman metric on both truth lines, and (d) it does not require any free parameter. It is NOT justified by any claim that it makes CellGemma rank drugs correctly: ranking agreement on SW 900 stays non-significant (0.266 vs null p95 0.455).

**Decision 2: capped-draw handling (the erlotinib promotion is a capping problem the clamp exposes, not a feature of the clamp).** Fixed now, before any sensitivity is computed:
1. The numeric prediction for every compound is still computed from ALL draws (as frozen). Outcome-chosen exclusion of draws is not allowed.
2. **CAP-UNRELIABLE flag (mandatory, scorer-independent):** for each (baseline, compound), cap rate = fraction of draws with stop_type != eos. If cap rate > 0.50 the compound is flagged CAP-UNRELIABLE. The threshold is fixed at 50% because it is above the highest published in-distribution cap rate (29.3%) and is the point at which most draws are runaway tails. A flagged compound's prediction is still reported and is still included in the per-compound Pearson table, but it is EXCLUDED from every cross-compound ranking, rank-based pass/fail criterion (reversal ranking, rank-based C1/C3-style tests), top-k shortlist, and drug-identification count. Rankings are computed on, and nulls re-permuted over, the remaining compounds only, with n stated. A flagged compound can never be promoted or demoted by the scorer; it can only be re-measured (e.g. different baseline/dose) or reported as not assessable.
3. Consequence stated up front: Erlotinib on SW 900 (cap 75%) is CAP-UNRELIABLE; its rank-1 under clamp is therefore not a result and must not be cited. Because a flagged compound cannot satisfy or violate a rank criterion, C3 becomes "not evaluable for flagged compounds" rather than pass or fail; the A6 published C3 values (pass frozen / fail clamped) are left as published. On Hs 766T most compounds will be flagged (cap 60% overall), which is consistent with that line already being unusable as a truth line.
4. Descriptive sensitivities (no decision power, reported in decoder_fix/CGP11/): S1 scoring on EOS-only draws where >= 8 EOS draws exist; S2 dedup-only vs clamp-only decomposition on A6; S3 ranking agreement and erlotinib/celecoxib ranks on the rankable (unflagged) set under frozen vs dedup+clamp.
5. The A9 fullplate run is unaffected by the flag in practice if no compound exceeds 50% capping (EOS rate 99.9%); the count of flagged compounds is reported.

**Decision 3: effect on C1-FP, report-only, no restatement.** Rerun the A9 scorer logic unchanged except that the l1000 `reconstruct` is replaced by (a) dedup-only and (b) dedup+clamp (bicr6/decoder_l1000_np_dedup_clamp.py, already frozen under A7a), on exactly the same 119 compounds x 16 draws (the same completions files and sha256), same seeds, permutations and bootstraps, into bicr6/fullplate/results_fullplate_119x16_dedup_clamp/ via a new copy of the scorer (score_fullplate.py itself is untouched). Report primary, residual-only and tertiary Spearman, null p95, drug-bootstrap CI, magnitude comparators, oracle, and the l1000 inversion fractions on these draws. **The A9 verdict (C1-FP PASS, 0.2076) is not restated under any outcome; the new numbers are a labelled sensitivity.** Rule for the l1000 decoder going forward, fixed now: if |primary rho(dedup+clamp) - 0.2076| <= 0.02 the two definitions are treated as equivalent for ranking and the unified v2 definition is used for l1000 as well (frozen reported alongside for one cycle); if the shift is larger the frozen l1000 definition stays primary for any statistic compared with C1-FP, both are reported, and the discrepancy is flagged as unexplained by the sign-inversion mechanism (the l1000 decoder is the one the external report found least inverted).

**Decision 4: new reproduction constants and re-freeze.** Under the adopted definition the pipeline's reproduction gate is: SW 900 Tahoe-control 4-draw set (two_arm/results/sw900_tahoe_baseline/completions_sw900_tahoe_baseline.jsonl, sha256 recorded in the output) must reproduce **median Pearson delta 0.46287 (+/-0.0005) and MDG median Pearson 0.38224 (unchanged; MDG does not depend on the decoder)**, and the 32-draw A6 panel must reproduce SW 900 0.4860 and Hs 766T 0.3664 (+/-0.0005). Full-precision constants, the sha256 of decoder_np_v2.py, the scorer, and the permutation-null p95 recomputed with the A6 seeds are written to decoder_fix/CGP11/repro_constants_v2.json before this amendment is closed. The frozen constants (0.45665, 0.38224; 0.4777 / 0.3357) remain valid for the frozen definition and are retained, not overwritten.

**Exact downstream scoring definition (also in decoder_fix/SCORING_DEFINITION_V2.md).** Tahoe decoder, per draw: parse tokens in order; keep only the FIRST mention of each in-vocabulary gene (sign of its first mention; later +/- mentions of the same gene are dropped); +GENE gets features [1, rank, n_up, n_down, task one-hot] with rank and n counted over the deduplicated lists; run the unchanged frozen decoder_forward; clamp +GENE residual to >= 0 and -GENE residual to <= 0; residual vector = mean over all draws; prediction = MDG + residual. Plus the Decision 2 cap flag. Tahoe SMILES stay as already decided (A8 Test C / A7b: match the training source).

## Amendment CMAP-1: model-free Connectivity Map (LINCS L1000) reversal ranking (2026-12-05 07:03 EST, Copeland: "Ok let's do the next steps and then write a paper")

**Label: CONFIRMATORY pre-registration of an independent, model-free arm, written before any GEO DE statistic or LINCS
score was computed.** Backup: PROTOCOL_before_amendment_cmap1_20261205.md. Full text: cmap/PREREGISTRATION.md (that file
governs; this is the summary). Nothing in Amendments 1-10 is changed. CPU/network only; does not use the AUICope GPU.
- Primary signature S-PROG: GSE26549 progressor (35) vs non-progressor (51) OPL, moderated t adjusted for biopsy time and
  treatment arm, BING genes, bottom-25% expression filter, top 150 up / 150 down with p < 0.05 (fallback to S-DYS if < 50
  in either direction). Secondary S-DYS: GSE30784 dysplasia (17) vs normal mucosa (45). GSE196296 and GSE181919 not used
  for scoring (n = 3 single lesion; n = 4 scRNA leukoplakia specimens).
- LINCS2020 Level 5 MODZ, trt_cp, 24 h, qc_pass, max-TAS signature per compound x cell line. Contexts: C-CORE (9 core lines,
  >= 4 lines; primary), C-BICR6 (119 compounds), C-ALL (secondary).
- Statistic: WTCS (Subramanian 2017), NCS per cell line, CLUE max-quantile compound summary; negative = reversal.
- Nulls: N1 1000 random gene sets (per-compound p, BH-FDR); N2 200 GSE26549 outcome-label permutations (coherence-preserving).
- Criteria: K1 FDR < 0.05 hit AND top-25 mean beyond N2 p95; K2 FLAG if erlotinib or celecoxib in top 10% of C-CORE;
  K3 isotretinoin/tretinoin descriptive; K4 S-PROG vs S-DYS rho > 0.2; actionable only if K1 pass, K2 no flag, K4 concordant.

### Amendment 10 (CGP-11) — results and closure (2026-12-05 07:40 EST). Backup: PROTOCOL_before_amendment10_results_20261205.md. The rules above were fixed before these were computed; nothing was changed after seeing them.

Files: decoder_fix/CGP11/ (capflag_analysis.py, capflag_summary.json, capflag_per_drug_table.csv, l1000_inversion.py/.json, repro_constants_v2.json, repro_4draw_v2/), bicr6/fullplate/score_fullplate_dedup_clamp_SECONDARY.py and results_fullplate_119x16_dedup/ and _dedup_clamp/, decoder_fix/scoring_v2.py, decoder_fix/SCORING_DEFINITION_V2.md. No existing file was altered or deleted.

**Decision 1 (adopt dedup+clamp for the tahoe decoder): CONFIRMED.** Paired per-drug Pearson change frozen -> dedup+clamp on the 32-draw A6 panel: SW 900 improved 12/14 compounds (2 slightly worse: Celecoxib -0.005, Everolimus -0.000), mean +0.026, Wilcoxon p = 0.0023; Hs 766T improved 11/14 (worse: Aspirin -0.014, Rapamycin -0.025, Retinoic acid -0.002), mean +0.043, p = 0.011. Largest single gains are the capped compounds (SW 900 Erlotinib +0.188; Hs 766T Afatinib +0.304), i.e. much of the gain is the clamp limiting damage from runaway outputs, not better drug-specific ranking.
- Decomposition on A6 SW 900 (S2), median Pearson all-14: frozen 0.4777; dedup-only 0.4782; clamp-only 0.4854; dedup+clamp 0.4860. The Pearson gain comes from the clamp; dedup alone adds ~0.0005 (but it removes the last-write-wins overwrite bug and the 4-draw set DE-Spearman).
- **Ranking is NOT improved by the clamp, and this must not be glossed.** Reversal-ranking agreement vs truth on SW 900: all 14 compounds frozen 0.235, dedup-only 0.345, clamp-only 0.213, dedup+clamp 0.266. On the 13 CAP-reliable compounds (null p95 0.4725): frozen 0.357, dedup-only 0.440, clamp-only 0.209, dedup+clamp 0.269 - none exceed the null under any definition, and the differences are within the noise of n = 13 (post hoc; not acted on; the pre-registered definition stays dedup+clamp). Hs 766T: 7/14 compounds flagged; reliable-7 agreement is negative under every definition (frozen -0.536, dedup+clamp -0.321, p95 0.679). The adoption claim is limited to Pearson fidelity and removal of a decoder artefact.

**Decision 2 (capped draws): the Erlotinib promotion is explained and neutralised, not hidden.**
- SW 900 CAP-UNRELIABLE set = {Erlotinib} (cap 75%; 24/32 draws hit 8,192 tokens). Hs 766T flagged (7): Afatinib, Bexarotene, Celecoxib, Erlotinib, Everolimus, Gefitinib, Imiquimod (hydrochloride).
- Under clamp Erlotinib was rank 1/14 on SW 900 (frozen 13/14) with a clamped reversal of 0.135 vs MDG 0.084 and a truth reversal of -0.001 (truth rank 6). Mechanism: capped draws emit thousands of +/- tokens; the clamp forces every one of them to a correct-signed, non-cancelling contribution, which inflates the projection onto the progression-signature axis. It is a property of runaway outputs, not of Erlotinib biology. Under v2 Erlotinib is not rankable; its rank is not a result. A6's published C3 values (frozen pass / clamped fail) are unchanged; under v2 C3 is "not evaluable" for flagged compounds. The A6 verdict was FAIL under both scorers regardless.
- Sensitivity S1 (EOS-only draws, compounds with >= 8 EOS draws): SW 900 median Pearson 0.4777 frozen / 0.4860 dedup+clamp (all 14 qualify; Erlotinib has exactly 8 EOS draws); Hs 766T 7 compounds, 0.3867 / 0.3829 (no gain). So dropping capped draws does not change the SW 900 conclusion and shows no clamp benefit on the uncapped Hs 766T compounds; draw exclusion was not adopted.
- Hs 766T reliable-7 median Pearson (0.374 v2) is below its MDG (0.488): CellGemma does not beat the mean-shift prior there under either definition.
- BICR6 (L1000) is unaffected by the flag: all 119 compound-dose groups have cap rate <= 6.25% (0 flagged).

**Decision 3 (C1-FP sensitivity, report-only; verdict NOT restated).** Same 119 compounds x 16 draws, same completions (sha256 in summary.json: completions_bicr6_rdkit 1ad5439b…, completions_bicr6_fullplate 9c47206c…), same seeds/permutations/bootstraps:

| l1000 definition | PRIMARY rho (MDG+res) | null p95 | drug-bootstrap 95% CI | SECONDARY residual-only | TERTIARY | beats M1/M2 | median Pearson (MDG) |
|---|---|---|---|---|---|---|---|
| **frozen (A9, published)** | **0.2076** | 0.1498 | [0.022, 0.386] | 0.3063 [0.139, 0.457] | 0.3430 | yes | 0.0996 (0.0909) |
| dedup only | 0.2105 | 0.1489 | [0.025, 0.389] | 0.3087 [0.140, 0.460] | 0.3515 | yes | 0.0992 |
| dedup + clamp | 0.2098 | 0.1489 | [0.025, 0.389] | 0.3366 [0.172, 0.484] | 0.3661 | yes | 0.0994 |

Primary shift under the adopted definition = +0.0022 (rule threshold 0.02), so the 0.208 primary is unchanged for practical purposes; residual-only moves +0.030. Sign inversion on L1000 is mild, as the external report said: 19.4% of +GENE tokens decode negative (364,920 tokens) and 4.8% of -GENE decode positive (276,739), over 1,904 draws, versus 46.4% / 25.8% for the tahoe decoder on SW 900. **The A9 verdict (C1-FP PASS, 0.2076, CI [0.022, 0.386]) stands as published under the frozen scorer; the dedup+clamp numbers are a labelled sensitivity and do not change what was reported.** Per the pre-declared rule (|shift| <= 0.02) the unified v2 definition is also adopted for the l1000 decoder going forward, with the frozen value reported alongside for one cycle.

**Decision 4 (new reproduction constants, written to decoder_fix/CGP11/repro_constants_v2.json).** SW 900 4-draw set: median Pearson delta **0.462870**, MDG median Pearson **0.382242** (unchanged), A6.5.4-style permutation-null median p95 0.38223 (frozen 0.36852); bootstrap 95% CI [0.452, 0.469]. A6 32-draw: SW 900 **0.485984**, Hs 766T **0.366386**. C1-FP sensitivity primary 0.20980. Retained frozen constants (still valid for the frozen definition): 0.456650 / 0.382242 / p95 0.368525; 0.477670 and 0.335668; C1-FP 0.207648. Code sha256 values are recorded in the same file. Tolerance 0.0005.

**Final decision.** Dedup+clamp (v2) is the PRIMARY scoring definition for all runs scored after this amendment, for both the tahoe and l1000 decoders, together with the mandatory CAP-UNRELIABLE flag. Exact definition: decoder_fix/SCORING_DEFINITION_V2.md. Caveats the paper must carry: the Pearson gain is small at the median (about +0.006 to +0.008) and comes mostly from the clamp limiting damage in runaway/capped outputs; the clamp does not improve and can lower reversal-ranking agreement; ranking verdicts are not affected because none of them cleared their nulls under either scorer except C1-FP, which is stable to this change.

*Amendment 10 erratum (2026-12-05 07:45 EST; backup PROTOCOL_before_amendment10_erratum_20261205.md).* Two wording fixes to the results block above, no numbers change. (1) In Decision 1 the parenthetical about dedup should read: "dedup alone adds about +0.0005 to the A6 median Pearson; its value is removing the last-write-wins overwrite of early +GENE hits (and it raised SW 900 all-14 ranking agreement from 0.235 to 0.345)". (2) The Erlotinib mechanism in Decision 2 is a hypothesis, not a tested result: the measured facts are the 75% cap rate, the clamped reversal of 0.135 (truth -0.001, truth rank 6) and the rank 13 -> 1 move; that the clamp turns runaway +/- token floods into coherent signature-axis projections is the likely explanation but was not isolated experimentally.


## Amendment 11 (screen34 / CGP-screen34): CellGemma generation for the 34-untested chemoprevention library on BICR6 + SW 900 (2026-12-05 07:20 EST, Copeland: "Ok let's do the next steps and then write a paper" / parent brief to run the generation arm)

**Label: CONFIRMATORY pre-registration of the generation arm only. Written BEFORE any screen34 completion is produced and BEFORE any dysplasia-reversal score is computed.** Backup: PROTOCOL_before_amendment11_screen34_20261205.md. Amendments 1–10 and CMAP-1 stand unchanged. Scoring definition = v2 (Amendment 10 / CGP-11): decoder_fix/SCORING_DEFINITION_V2.md and scoring_v2.py; L1000 path uses bicr6/decoder_l1000_np_dedup_clamp.py. Tahoe SMILES stay Kekulé (Amendments 7b/8).

### A11.1 Scope
Generate CellGemma predicted residual profiles for the **34 compounds with `prior_oral_trial == untested`** in drug_library/candidates_with_rdkit_canonical.csv (and candidates.csv), on two cultured baselines that terminate cleanly. Downstream these profiles will be scored for reversal of an oral dysplasia / progression signature (being defined in parallel; CGP-16 / CMAP-1 S-PROG). **This amendment does NOT compute the final reversal ranking** — only generation, QC, and scoring-v2 decoding up to predicted profiles.

Known-answer anchors (erlotinib, celecoxib, metformin, retinoids, etc.) are NOT regenerated here. They are reserved for a later dated amendment if a same-settings control set is needed; existing A6 / BICR6 completions differ in SMILES format and/or dose and must not be mixed into the screen34 ranking without an explicit bridging rule.

### A11.2 Baselines
| baseline key | Source / Mean Global origin | Seed index | Role |
|---|---|---|---|
| `BICR6_l1000_level3` | Exact Source and Mean Global blocks reused byte-for-byte from bicr6/prompts_bicr6.jsonl (DMSO-13 L1000 Level 3 control; top-1000 / top-1000 of max(0, ctrl+MDG_l1000)) | 11 | **Primary** — cultured head-and-neck squamous line; C1-FP EOS 99.95%; predicted-vs-measured ranking concordance Spearman 0.208 (n=119, p=0.011) |
| `anchor_SW_900_tahoe` | Exact Source / Mean Global blocks reused from two_arm/prompts/prompts_anchor_SW_900_tahoe.jsonl (Tahoe-control SW 900) | 9 | **Secondary** — cultured lung squamous line; A6 EOS ~91.7% overall (Erlotinib 75% cap is the known EGFR outlier) |

Patient / tissue Sources are closed (tissue-vs-culture termination failure). DOK is not used in this arm.

### A11.3 Compounds, dose, SMILES
- Set: 34 untested rows, screening_rank order as in the CSV.
- Concentration: **5.0 uM** for all (matches the 14-drug panel and candidates.csv `screening_concentration`).
- Prompt fields: `Drug name:` = `prompt_drug_name`; `Drug SMILES:` = `prompt_smiles` (Tahoe drug_metadata Kekulé where in Tahoe; PubChem stereo-free otherwise). Not RDKit-rewritten. `prompt_smiles_is_kekule` recorded per row.
- Prompts file: screen34/prompts/prompts_screen34.jsonl (68 rows = 34 × 2 baselines). sha256 `f7c767418c11947fff71ab7920b83e6472cae67ac2229580500d4f6e3ca9b6c4`.

### A11.4 Draw count and sampler (locked)
- **8 draws** per (baseline, compound, 5.0 uM).
- Justification: Amendment 6 found gene-level Pearson stable by ~8 draws on SW 900; C1-FP used 16 for the ranking gate but its subsample curve stabilized by n≈50 compounds (compound count, not draws). Prefer finishing reliably over maximum draws (parent brief). Total generations = 34 × 2 × 8 = **544**.
- Sampler (unchanged from card / A6 / BICR6): temperature 0.7, top_k 64, top_p 0.95, min_p 0.0, samplers temperature→top_k→top_p, n_predict 8192, stop `<turn|>`, cache_prompt.
- Seed formula (unchanged): `seed = 100000 * baseline_index + 100 * int(prompt_sha[:4], 16) % 1000 + draw`.
- Runner: screen34/src/run_screen34.py (sha256 `f696659ac8a1d32d4815af608575bd876a1b982462851eb5f16167ed0bf8dca0`), 4 parallel slots, resumable jsonl append, draw-major job order. Completions: screen34/results/completions_screen34.jsonl on the box; mirrored under C:\Users\lacha\cellgemma-two-arm\screen34\ on AUICope.

### A11.5 GPU time estimate (pre-run)
From C1-FP full-plate (BICR6, median 633 tokens, median elapsed 11.6 s/draw, 4 workers, wall ~5457 s for 1744 gens) and A6 SW 900 (median ~1071 tokens, median elapsed 17.9 s):
- Expected wall ≈ 0.5×544×11.6/4 + 0.5×544×17.9/4 ≈ **33–40 minutes**. Upper bound ~70 min if many SW 900 draws approach the 8192 cap (EGFR-class compounds).
- Actual wall will be recorded in the generation report; this estimate is not a success criterion.

### A11.6 Scoring definition for decoded profiles (v2, locked before generation)
Per draw, then average (both baselines; decoder weights match the baseline's training scale):
1. Keep only the **first** mention of each in-vocabulary gene (sign of first mention).
2. Rank / n_up / n_down over the deduplicated lists; frozen decoder_forward.
3. Clamp: +GENE residual → max(0, ·); −GENE residual → min(0, ·).
4. Residual = mean over **all** draws (no draw dropped for outcome); prediction = MDG + residual.
5. **CAP-UNRELIABLE flag**: per (baseline, compound), cap_rate = share of draws with stop_type ≠ eos. If cap_rate > 0.50, the compound is still reported and may appear in per-compound tables, but is **excluded from every cross-compound ranking / shortlist**; nulls redone over remaining n.
- BICR6 path: bicr6/decoder_l1000_np_dedup_clamp.py + BICR6 DMSO-13 control.
- SW 900 path: decoder_fix/scoring_v2.reconstruct (Tahoe) + control_anchor_SW_900_tahoe.json.

### A11.7 Eventual reversal scoring (declared now; NOT run in this amendment)
When CGP-16 / the dysplasia signature S is available (gene weights or up/down sets on a gene universe overlapping the decoder):
- Per (baseline, compound): reversal score = −⟨prediction, S⟩ / (‖prediction‖‖S‖) or the signed projection onto S equivalent to prior project practice (exact formula to be written into the scoring amendment that consumes these profiles; must be fixed before looking at compound ranks).
- Rank compounds ascending by reversal (strongest reversal first) within each baseline, after dropping CAP-UNRELIABLE.
- **Null**: label-permutation or random-signature null over the rankable set; report Spearman of model rank vs null and a drug-bootstrap CI. Cross-baseline concordance (BICR6 vs SW 900 ranks) is descriptive.
- Sanity (when anchors are later generated under identical settings, separate amendment): erlotinib and celecoxib must not dominate the top of the shortlist (same spirit as CMAP-1 K2).

### A11.8 What counts as an uninformative result (pre-declared)
Any of the following makes the generation arm uninformative for triage, without amending the protocol after the fact:
1. BICR6 primary EOS rate < 90% overall, or > 25% of compounds CAP-UNRELIABLE on BICR6.
2. More than half of compounds CAP-UNRELIABLE on SW 900 (secondary soft-fail; BICR6 may still stand alone).
3. Predicted profiles are near-identical across drugs after v2 decode (median pairwise cosine of residuals > 0.95 among BICR6 rankable compounds) — i.e. the generic mean-shift prior dominates and there is nothing to rank.
4. (Deferred to the scoring amendment) Reversal ranks that put known clinical failures at the top once anchors exist under the same settings.

### A11.9 Deliverables (this amendment)
- completions_screen34.jsonl (incremental)
- per-compound QC (EOS rate, token counts, duplicate-gene rates, cap flags)
- decoded predicted profiles under scoring v2 (per baseline)
- REPORT_GENERATION_<date>.md on the box and mirrored to the PC
- Explicit handoff note: what the dysplasia-signature scoring step still needs

### A11.10 Caveats that travel with these results
- C1-FP predicted-vs-measured ranking concordance on BICR6 is only Spearman **0.208** (n=119, p=0.011, CI [0.022, 0.386]); any shortlist is triage-grade, not a hard ranking.
- EGFR-class compounds return the generic mean-shift prior on the BICR6 plate and will score as noise; SW 900 Erlotinib-class capping is known.
- Clamp (v2) improves Pearson fidelity but does **not** improve ranking (Amendment 10).
- Interruptions: if a worker is interrupted mid-run, **resume** without killing llama-server or restarting from scratch; do not amend this protocol to paper over an interruption.


## Amendment CMAP-1b: secondary two-pole progression-axis score (2026-12-05 07:20 EST, Copeland's design addition relayed by the parent agent)
Backup: PROTOCOL_before_amendment_cmap1b_20261205.md. Full text in cmap/PREREGISTRATION.md (CMAP-1b). Secondary only;
the CMAP-1 primary one-sided reversal analysis is unchanged. Written after the observed one-sided scores were seen and
before any TCGA download or axis score. Axis = TCGA-HNSC primary tumour vs solid-tissue normal (oral cavity subsite if
>= 15 normals), moderated t per BING gene; validated by GSE30784 normal < dysplasia < cancer ordering. Compound score =
normal-ward cosine of the L1000 signature on the axis, with projection and orthogonal residual reported. Confound control:
M-MAG (||z||) and M-PROLIF (40-gene cell-cycle) comparators plus a de-proliferated axis (proliferation genes zeroed and
the proliferation-correlation direction removed). K6: de-proliferated axis must still validate, have >= 1 FDR < 0.05
compound vs 200 gene-permuted axes with top-25 beyond null p95, and |rho| < 0.5 with both comparators; otherwise the
axis is reported as not distinguishable from proliferation/effect size.


## Amendment 11: Full-precision (BF16 GGUF) control for termination and ranking (A11) (2026-12-05 ~11:20 EST, Copeland: "Sure run it if we can" / pt158u)

**Label: CONFIRMATORY for the single question "do the paper's two main findings (silent off-distribution non-termination; modest compound ranking on BICR6) hold at full precision, or are they artefacts of Q8_0 / llama.cpp?"** Written AFTER a feasibility probe on AUICope (RTX 4070 Ti SUPER, 16 GB) and BEFORE any BF16 completion for the panels below. Backup: `PROTOCOL_before_amendment11_fullprec_20261205.md`. Nothing in Amendments 1–10 is revised or re-scored. Folder: `fullprec_control/` (new files only).

### A11.0 Feasibility (measured before this amendment)

- Weights: `galinilin/cellgemma-e4b-GGUF` file `cellgemma-e4b-BF16.gguf` (14.415 GB on disk), downloaded to `fullprec_control/models/`. No prior BF16/HF weights were on the PC; only Q8_0 (~8 GB) was cached.
- Server: `llama-server` with `-m …/cellgemma-e4b-BF16.gguf -c 16384 -ngl 99 --parallel 1 --port 8080`. Loads successfully; GPU memory ~10.6 GB used / 16.4 GB total (headroom ~5.5 GB). **No CPU offload required.**
- Throughput probe (identical sampler to the paper: T 0.7, top_k 64, top_p 0.95, stop `<turn|>`): ~**56 tokens/s** decode; prompt eval ~0.4–0.7 s for a 4,143-token Source prompt. Comparable to Q8_0 (~55–80 tok/s in prior logs).
- The prior Q8_0 `llama-server` (PID that held ~7.6 GB VRAM) was stopped only to free the GPU for this control; no other compute jobs were using port 8080.

### A11.1 Serving stack (fixed)

- Model file: BF16 GGUF above (unquantized weights in GGUF form; same USER_DEFINED gene-token fix as Q8_0).
- Context 16,384; **1 parallel slot** (VRAM headroom does not safely support 4×16k as with Q8_0).
- Sampler unchanged: temperature 0.7, top_k 64, top_p 0.95, min_p 0, samplers temperature→top_k→top_p, n_predict 8192, stop `["<turn|>"]`, cache_prompt true.
- Seed formula unchanged: `seed = 100000*seed_index + 100*int(prompt_sha[:4],16)%1000 + draw`.
- **We are not running the Hugging Face `transformers` BF16 checkpoint in A11.** A GGUF BF16 vs Q8_0 comparison isolates quantization under the same runtime. A separate HF `transformers` run remains an open question if A11 clears.

### A11.2 Termination panel (A11.T)

**Prompts (frozen file):** `fullprec_control/prompts_termination_panel.jsonl` — 21 prompts:
- E1 oral-identity set: 8 baselines × Celecoxib/Rapamycin 5.0 µM (16 prompts; identical prompt_sha to E1).
- DOK_lenadj_corr × Celecoxib/Rapamycin 5.0 µM (2; uncalibrated DOK, known Q8 fail).
- Hs_766T_tahoe_k20_v2 × Celecoxib/Rapamycin 5.0 µM (2; in-distribution weak terminator).
- card_example_A549_Panobinostat 0.5 µM (1; model-card example that capped 6/6 on Q8).

**Draws:** 3 per prompt (draw ids 0,1,2) → **63 generations**. Seed index **51**. Tag `A11_BF16`. Workers **1**.

**Q8 reference (not re-run):** E1 completions; DOK_lenadj_corr standard draws; Hs 766T Celecoxib/Rapamycin from a6_panel; reproduction_check card_example sampled draws.

**Primary endpoints (pre-declared):**
1. SW900_tahoe EOS count / 6 under BF16.
2. Pooled E1 tissue (7 baselines) EOS count / 42 under BF16.
3. DOK_lenadj_corr EOS / 6; Hs_766T EOS / 6; card_example EOS / 3.
4. Two-sided Fisher exact: BF16 vs matched Q8 on (a) SW900 and (b) pooled E1 tissue.

**What would mean quantization matters (termination):**
- Tissue EOS under BF16 is ≥ 6/42 **and** Fisher p < 0.05 vs Q8's 1/42, **or**
- DOK EOS under BF16 is ≥ 3/6 while Q8 was ≤ 1/36 on uncalibrated DOK, **or**
- SW900 EOS under BF16 is ≤ 3/6 (in-distribution breaks at BF16).
Any of these → report "Q8_0 / this serving path contributed to the observed pattern." Otherwise → report "BF16 reproduces the Q8 termination pattern; the paper's Q8_0 caveat can be softened for termination."

### A11.3 Ranking panel (A11.R)

**Prompts (frozen):** `fullprec_control/prompts_ranking_A7.jsonl` — the 10 Amendment-7 primary BICR6 compounds (RDKit SMILES), identical prompt bytes to `bicr6/prompts_bicr6_rdkit.jsonl` tier=primary.

**Draws:** **8 per compound** (draw ids 0–7) → **80 generations**. Seed index **11** (same seed index as the BICR6 RDKit/full-plate runs, so draw k uses the same seed formula term as Q8 draw k). Tag `A11_BF16`. Workers **1**.

**Why 8, not 16 or 119:** Throughput supports ~80 EOS draws in ~20–30 min after the termination panel; 8 draws matches the A9 split-half reliability knee (8-vs-8 ρ≈0.855 for predicted reversal). Full 119×16 is not required to test quantization; matched per-draw agreement with existing Q8 draws is.

**Primary endpoints (pre-declared):**
1. Generation QC: EOS rate on the 80 BF16 draws (Q8 was 100% on these 10×16).
2. Matched (compound, draw) signed-gene Jaccard of BF16 content vs Q8 content from `bicr6/completions_bicr6_rdkit.jsonl` draws 0–7 (median over 80 pairs).
3. Spearman across the 10 compounds of BF16 mean-over-8 predicted PRIMARY reversal vs Q8 mean-over-8 PRIMARY reversal (same frozen decoder/scorer as C1-FP, restricted to these 10). Optional if scorer runtime permits on the box after generation; if deferred, (1)–(2) still stand.

**What would mean quantization matters (ranking):**
- Median matched Jaccard < 0.50, **or**
- EOS rate ≤ 70/80, **or**
- BF16-vs-Q8 predicted-reversal Spearman < 0.80 (if scored).
Otherwise → report "BF16 generations agree closely with Q8 on this arm; ranking at Q8_0 is not an obvious quantization artefact."

### A11.4 Runtime budget and stop rule

- Estimated wall from probe: termination ~2.0–2.5 h (many caps at ~8192/56 ≈ 146 s); ranking ~0.3–0.5 h; total **≲ 3.5 h** at 1 slot.
- If a single generation exceeds 30 minutes, abort that draw, log it, continue.
- Do not fall back to Q8 mid-panel. Do not change -ngl, -c, or sampler after the first A11 completion is written.
- After both panels: restore Q8_0 server for day-to-day use unless the user asks otherwise.

### A11.5 Out of scope

- HF `transformers` + original `google/cellgemma-e4b` weights.
- Re-running full C1-FP 119×16 at BF16.
- Changing Source construction or prompts.

## Amendment 12 (CGP-21): Hugging Face `transformers` termination spot-check on the original checkpoint (A12) (2026-12-06 ~20:45 EST, Copeland approved / pt193u "Set it up"; Copeland's stop-token, parity and pre-registration requirements relayed by the parent agent)

Written **before the first A12 generation**. Closes, or fails to close, manuscript open question 1 (readiness review item 7): does the silent non-termination on tissue Sources reproduce under the reference implementation (`transformers` `generate()` on the original `google/cellgemma-e4b` BF16 weights), or is it specific to the llama.cpp / community GGUF serving path?

### A12.1 Stack (fixed)

- Weights: `google/cellgemma-e4b` at revision `6212145e0131d3744171739ea5232afc6aaa7c76` (3 BF16 safetensors shards, 15.46 GB; downloaded 2026-12-06 to the AUICope HF cache; not gated). ExpressionDecoder heads not used (termination only).
- AUICope, RTX 4070 Ti SUPER 16 GB, Windows. Dedicated venv `hf_transformers_check/.venv`: Python 3.11.9, torch 2.11.0+cu128, transformers 5.26.0, accelerate 1.16.0 (the global Python has CPU-only torch 2.10 and transformers 4.57.6 without `gemma4`; left untouched).
- Placement: BF16, all modules on `cuda:0` except `model.embed_tokens_per_layer` (3.04 B params, ~6.1 GB), which stays resident in CPU RAM; its rows are looked up on CPU and copied to the GPU each step. This is an exact lookup (no numerical change) and avoids streaming 6 GB per step through accelerate offload. Fallback if this fails to load: `device_map='auto'` with `max_memory` (logged if used).
- Prompt wrapping exactly as the model card's `generate()`: `"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"`, tokenized with `add_special_tokens=False`. The stored llama.cpp prompt strings already are `<|turn>user\n…Target: <turn|>\n<|turn>model\n`, so the HF input is `"<bos>" +` the stored prompt. The repository has no chat template, so `apply_chat_template` is not applicable; the card's literal format is used.
- **Token-id parity (measured before this amendment):** for all four prompts, HF ids (`"<bos>"+prompt`, `add_special_tokens=False`) are identical to llama-server `/tokenize` of the same GGUF (`add_special=true`, and `"<bos>"+prompt` with `add_special=false`): 4,188 tokens each, matching `prompt_n` = 4,188 recorded in the llama.cpp completions where an uncached value exists. `hf_transformers_check/token_parity.json`.
- Stop ids: union of tokenizer `<eos>` (1), `<turn|>` (106) and `generation_config.eos_token_id` (1) → `[1, 106]` (the card passes `[eos, <turn|>]`).
- Sampler: `do_sample=True`, `temperature=0.7`, `max_new_tokens=8192`; `top_k=64`, `top_p=0.95` inherited from the repo `generation_config` (identical to the llama.cpp runs' `top_k=64, top_p=0.95, min_p=0`). Per-draw seed `21,000,000 + 1000·(int(prompt_sha[:4],16) mod 100) + draw`, set by `torch.manual_seed` immediately before each `generate()`. Per-draw wall-clock safety cap 3,600 s (`max_time`).

### A12.2 Design (fixed)

Drug **Rapamycin 5.0 µM** for every Source (used for all four in llama.cpp). Exact prompts selected by `prompt_sha`:

| Label | Source | Prompt file | prompt_sha | llama.cpp Q8_0, same prompt |
|---|---|---|---|---|
| a1 tissue | TS_tongue_basal (E1) | `oral_identity_test/prompts_oral_identity.jsonl` | `a7a339b18970ec9a` | 0/3 EOS (3/3 capped) |
| a2 tissue | gingiva_keratinocyte_normal (E1) | same | `825fbd14884b040d` | 0/3 EOS (3/3 capped) |
| b calibrated | anchor_SW_900_depmap_tahoecal (D3) | `dok_fix/prompts_anchor_SW_900_depmap_tahoecal_8drug_5uM.jsonl` | `641586f03d1312f5` | 12/12 EOS (part of the 24/24 panel) |
| c in-distribution | SW900_tahoe (E1, same batch as a1/a2) | `oral_identity_test/prompts_oral_identity.jsonl` | `b9a54a8a554aa2f0` | 3/3 EOS (anchor_SW_900_tahoe Rapamycin 45/45 across experiments) |

(The parent brief called (b) "Tahoe-calibrated DOK, 24/24"; in the data the 24/24 Source is the Tahoe-calibrated DepMap SW 900. Calibrated DOK capped 0/15, so it cannot serve as the termination validity control.)

- **Draws:** 10 per Source → 20 tissue + 10 + 10 = 40, interleaved by draw index (a1, a2, b, c, a1, a2, b, c, …) so any partial run is balanced.
- **Pre-declared cut rule:** after the first four draws, if the projected total exceeds ~10 h, reduce to 5 per Source (10 tissue), or 3 per Source (6 tissue) if 5 still exceeds ~10 h. Draws already written are kept. The bar below is applied at whichever count is completed and is fixed now for each.

### A12.3 Outcome definitions (per draw)

- **EOS-terminated:** the last generated id is in `[1, 106]` (`<eos>` or `<turn|>`).
- **limit:** 8,192 new tokens with no stop id anywhere in the generated ids and no `<turn|>`/`<eos>` string in the `skip_special_tokens=False` decode.
- **harness_missed_stop:** budget reached (or loop ended) but a stop id or stop string appears in the output. Any occurrence means the harness is faulty; such draws are not counted as limit.
- **other:** ended below budget without a stop id (e.g. hit the 3,600 s safety cap); reported separately and not counted as EOS.
- Also recorded per draw: n generated, stop id, wall time, tok/s, signed / distinct / repeated gene counts (same parser as `paper/scripts/build_master_draws.py`), first positions of the stop ids and strings, the raw text, seed, versions and model revision.

### A12.4 Decision bar (fixed before the first generation)

Copeland's rule: if tissue Sources EOS-terminate at a material rate under `transformers`, termination failure is runtime-dependent and the title must be narrowed to the serving path.

| Tissue draws completed (a1 + a2) | Runtime-dependent → retitle to the serving path | Reproduces in the reference implementation | Partial: report as such, no retitle |
|---|---|---|---|
| 20 (10 per Source) | **≥ 6/20 EOS** | **0/20 EOS** | 1–5/20 |
| 10 (5 per Source) | ≥ 3/10 | 0/10 | 1–2/10 |
| 6 (3 per Source) | ≥ 2/6 | 0/6 | 1/6 |

**Validity check (applied first):** the calibrated (b) and in-distribution (c) Sources must each mostly terminate: **≥ 7/10** (≥ 4/5 at 5 per Source; ≥ 3/3 at 3 per Source). Any `harness_missed_stop` draw also fails validity. If validity fails, the harness is suspect, no conclusion is drawn about the tissue result, and the discrepancy itself is reported. Tissue results are interpreted only if validity passes.

### A12.5 Deliverables and paths (AUICope `C:\Users\lacha\cellgemma-two-arm\hf_transformers_check\`)

`run_hf_check.py`, `token_parity.py`, `token_parity.json`, `results.jsonl` (one line per draw, appended incrementally), `results_manifest.json` (versions, placement map, sampler, seeds), `run.log`, and stdout/stderr logs. No manuscript change until the run completes and the bar is applied.

### A12.6 Out of scope

Ranking or decoder scoring under `transformers`; other drugs; changing the sampler, budget, placement or prompts after the first A12 draw is written.

### A12.7 Results (appended 2026-12-07 ~05:20 EST, after the run; nothing above this heading was changed)

Run on AUICope 2026-12-06 20:43 → 2026-12-07 04:47:03 EST (`run.log`: ALL DONE), 40/40 draws, no restarts, stack exactly as in A12.1 (`results_manifest.json`; every record carries the same versions and sampler block). Counts recomputed from `hf_transformers_check/results.jsonl` by `paper/scripts/a12_summary.py` (classification re-derived from stop ids and the `skip_special_tokens=False` decode; it matches the stored labels and all 40 `run.log` lines).

| Source | EOS | limit (8,192) | harness_missed_stop | other | tokens | stop id on EOS |
|---|---|---|---|---|---|---|
| a1 TS_tongue_basal | 0/10 | 10 | 0 | 0 | 8,192 (all) | — |
| a2 gingiva_keratinocyte_normal | 1/10 | 9 | 0 | 0 | 39 (EOS draw); 8,192 (others) | 1 `<eos>` |
| b anchor_SW_900_depmap_tahoecal | 10/10 | 0 | 0 | 0 | 539–725 | 1 `<eos>` (10/10) |
| c SW900_tahoe | 10/10 | 0 | 0 | 0 | 365–641 | 1 `<eos>` (10/10) |

No capped draw contains id 1 or 106, or the strings `<eos>`/`<turn|>`, anywhere in its output; every EOS draw contains exactly one stop id, at the end. All 21 EOS stops were on `<eos>` (id 1); `<turn|>` (106) was never emitted. Throughput ~5.75 tok/s (capped draws ~1,400 s each).

**Pre-registered bar (A12.4), applied as written.**
- Validity: b 10/10 and c 10/10 (≥ 7/10 each), 0 harness_missed_stop → **valid**.
- Tissue: **1/20 EOS** (Wilson 95% CI 0.009–0.236). The bar is ≥ 6/20 → runtime-dependent; 0/20 → reproduces; 1–5/20 → partial. **Verdict: partial (report as such; no retitle).**

Descriptive note (not part of the verdict): the single tissue EOS (a2 draw 6, seed 21075006) stopped after 39 tokens with 19 signed genes (all `+`, 18 distinct), 7.4 s. It resembles the early-stop outliers seen under llama.cpp (the 11-token E4 skin `requant_len` Rapamycin draw) more than a normal termination (in-distribution EOS draws here ran 365–725 tokens). The other 19 tissue draws ran to the cap. Capped profiles matched the llama.cpp Q8_0 E1 Rapamycin draws on the same prompts: a1 median 3,296 distinct / 800 repeated genes (range 551–1,102) vs llama.cpp 3,281 / 814 (715–833, n = 3); a2 2,883 / 1,212 (985–1,276) vs 2,800 / 1,296 (1,084–1,407, n = 3).

Served-GGUF stop tokens (checked 2026-12-06 before the run, same llama.cpp build b12931-cdaf1d9e8): GGUF `tokenizer.ggml.eos_token_id` = 1; the startup log lists EOG tokens 1 `<eos>`, 50 `<|tool_response>`, 106 `<turn|>` (`</s>` removed from EOG); `/tokenize` with pieces gives `<eos>` = 1, `<turn|>` = 106, the same ids as the HF tokenizer. llama.cpp therefore stopped on either id in the earlier runs (plus the `<turn|>` stop string), and none of the 3,534 llama.cpp records parsed by `build_master_draws.py` contains `<eos>`, `<turn|>`, `<|turn>` or `</s>` text in `content` (`stopping_word` was empty in all of them).

## Amendment 13 (A13): Hugging Face `transformers` replication of the Source-construction-convention contrast (uncalibrated DepMap SW 900) (2026-12-07 ~05:38 EST, Copeland approved / pt207u "Yeah we might as well do those too"; relayed by the parent agent)

Written **before the first A13 generation**. A12 ran the Tahoe-calibrated DepMap SW 900 Source under `transformers` (b: 10/10 EOS) but not the uncalibrated one, so the drug-matched construction-convention contrast (uncalibrated 0/8 vs calibrated 24/24, llama.cpp) rested on llama.cpp alone. A13 runs the uncalibrated Source under the same reference implementation.

### A13.1 Stack (identical to A12.1; nothing changed)

Official `google/cellgemma-e4b` rev `6212145e0131d3744171739ea5232afc6aaa7c76` BF16; AUICope RTX 4070 Ti SUPER 16 GB; A12 venv (`hf_transformers_check/.venv`: Python 3.11.9, torch 2.11.0+cu128, transformers 5.26.0, accelerate 1.16.0); `embed_tokens_per_layer` resident on CPU, all other modules on `cuda:0`; prompt `"<bos>" +` stored prompt, `add_special_tokens=False`; `do_sample=True`, `temperature=0.7`, `top_k=64`, `top_p=0.95` (repo `generation_config`), `max_new_tokens=8192`, `eos_token_id=[1 <eos>, 106 <turn|>]`, per-draw `max_time=3600 s`. Same stop classification as A12.3 (EOS = last id in `[1, 106]`; `limit`; `harness_missed_stop` = stop id or `<eos>`/`<turn|>` string in a non-terminated output; `other`), same per-draw record and manifest fields. The A13 runner (`hf_transformers_check_a13/run_hf_check_a13.py`) is a copy of `run_hf_check.py` that differs only in the Source list, the seed block and the task label; A12 files and outputs are not modified.

### A13.2 Design (fixed)

- **One Source, 10 draws:** `anchor_SW_900` (uncalibrated DepMap 24Q2 bulk TPM SW 900; `two_arm/prompts/prompts_anchor_SW_900.jsonl`, 232,432 B, sha256 `f1940d9e…8f59b95`, identical on box and AUICope), drug **Rapamycin 5.0 µM**, `prompt_sha` `7f685de476e1511a` (sha256(prompt)[:16], asserted at load). Nearest-Tahoe-line Kendall τ = 0.243 (RKO; `paper/data/tau_one_path.csv`), against 0.497 for the calibrated version of the same line.
- **Reference (llama.cpp Q8_0, same prompt):** 0/4 EOS (4/4 capped at 8,192; seeds 300600–300603, E0). Drug-matched with Celecoxib (prompt_sha `2189ea79a65331d1`): 0/8 EOS in total. Across all 14 drugs the uncalibrated Source terminated 2/56. The Tahoe-calibrated Source terminated 24/24 (Celecoxib and Rapamycin × 12; Fisher p = 9.5 × 10⁻⁸ vs 0/8).
- **Seeds:** a new block, `22,000,000 + 1000·(int(prompt_sha[:4],16) mod 100) + draw` = **22,016,000 … 22,016,009** (draws 0–9; A12 used the 21,xxx,xxx block). `torch.manual_seed` and `cuda.manual_seed_all` immediately before each `generate()`.
- **No interleaved controls.** A12 controls b (Tahoe-calibrated SW 900, 10/10 EOS, 539–725 tokens) and c (Tahoe SW 900, 10/10 EOS) used the same runtime, weights, placement, sampler, stop ids and budget and serve as the reference; they are not re-run. The only intended difference between A13 and A12 b is the Source construction (uncalibrated vs Tahoe-calibrated profile: the `Source:` gene list and the `Mean Global prediction:` gene list, both derived from the baseline profile, differ; the template text, drug, SMILES and concentration are byte-identical; checked segment-wise).
- **Token-id parity (measured before this amendment, `hf_transformers_check_a13/token_parity.json`):** HF ids of `"<bos>"+prompt` (`add_special_tokens=False`) are identical to llama-server `/tokenize` of the same Q8_0 GGUF (`add_special=true`, and `"<bos>"+prompt` with `add_special=false`; CPU-only server on port 8081, started and stopped for this check): 4,188 tokens, matching `prompt_n` = 4,188 of the first (uncached) llama.cpp Rapamycin draw. Special ids as in A12 (bos 2, eos 1, `<turn|>` 106).

### A13.3 Outcome definitions

As A12.3.

### A13.4 Decision bar (fixed before the first generation)

| EOS-terminated draws of 10 | Reading |
|---|---|
| **0–2 / 10** | The construction-convention contrast **reproduces under `transformers`**: the uncalibrated Source still fails to terminate. |
| **≥ 7 / 10** | **Runtime-dependent**: the uncalibrated Source terminates under `transformers`; the contrast cannot be claimed as runtime-independent, and the manuscript says the contrast is specific to the llama.cpp serving path. |
| **3–6 / 10** | **Partial**: reported as such; the contrast is not claimed as reproduced. |

**Validity (applied first):** parity must hold (it does, above), and any `harness_missed_stop` draw invalidates the run (no conclusion drawn; the discrepancy is reported). Draws of kind `other` are reported separately and not counted as EOS.

**Pre-stated descriptive comparison (not part of the verdict):** Fisher exact test (two-sided) of A13 uncalibrated EOS counts against A12 b 10/10 (for 0/10 vs 10/10, p = 1.08 × 10⁻⁵); also the A13 capped-draw degeneration profile (signed / distinct / repeated gene counts) against the llama.cpp uncalibrated draws. The cross-runtime comparison with the llama.cpp 0/4 (Rapamycin) or 0/8 (both drugs) is descriptive only.

### A13.5 Deliverables and paths (AUICope `C:\Users\lacha\cellgemma-two-arm\hf_transformers_check_a13\`)

`run_hf_check_a13.py`, `token_parity_a13.py`, `token_parity.json`, `sw900_truth_completions.jsonl` (copy of the llama.cpp completions from the box, used only for the `prompt_n` cross-check), `results.jsonl` (one line per draw, appended incrementally), `results_manifest.json`, `run.log` (same line format as A12; ends with `ALL DONE`), stdout/stderr logs. No manuscript change until the run completes and the bar is applied.

### A13.6 Out of scope

Ranking or decoder scoring under `transformers`; other drugs or Sources; changing the sampler, budget, placement, prompt or seeds after the first A13 draw is written.

### A13.7 Results (appended 2026-12-07 ~07:40 EST, after the run; nothing above this heading was changed)

Run on AUICope 2026-12-07 05:38:49 → 07:09:49 EST (`hf_transformers_check_a13/run.log`: ALL DONE), 10/10 draws, no restarts, stack exactly as in A13.1 (`results_manifest.json` is identical to the A12 manifest in versions, model path, placement map, sampler block, stop ids and prompt wrapping; every record carries the same versions and sampler block). Counts recomputed from `hf_transformers_check_a13/results.jsonl` by `paper/scripts/a13_summary.py` → `paper/data/a13_summary.json` (classification re-derived from stop ids and the `skip_special_tokens=False` decode; it matches the stored labels and all 10 `run.log` lines). Seeds 22,016,000–22,016,009; `prompt_sha` `7f685de476e1511a`; 4,188 prompt tokens in every record (HF ids identical to llama-server `/tokenize`, `token_parity.json`: `all_identical` true).

| Source | EOS | limit (8,192) | harness_missed_stop | other | tokens | stop id on EOS |
|---|---|---|---|---|---|---|
| u anchor_SW_900 (uncalibrated DepMap), Rapamycin 5.0 µM | **1/10** | 9 | 0 | 0 | 6,546 (EOS draw 0); 8,192 (draws 1–9) | 1 `<eos>` |

No capped draw contains id 1 or 106, or the strings `<eos>`/`<turn|>`, anywhere in its output; the one EOS draw contains exactly one stop id, at the end. Draw 0 (seed 22016000) stopped on `<eos>` (id 1) after 6,546 tokens, 3,270 signed genes, 2,540 distinct, 730 repeated (a long degenerate list that ended below the cap). Draws 1–9 ran to the cap: signed 4,089–4,096, distinct 2,863–3,200 (median 2,963), repeated 889–1,230 (median 1,129). Throughput ~14.6–15.0 tok/s (about 550 s per capped draw), about 2.5× the A12 rate with the same recorded software, weights and placement; the cause was not investigated, and wall-clock does not enter the stop rule or the bar.

**Pre-registered bar (A13.4), applied as written.**
- Validity: token-id parity holds and 0 harness_missed_stop → **valid**.
- Result: **1/10 EOS** (Wilson 95% CI 0.018–0.404). The bar is 0–2/10 → the construction-convention contrast reproduces under `transformers`; ≥ 7/10 → runtime-dependent; 3–6/10 → partial. **Verdict: reproduces under `transformers`.** The title is unchanged.

Descriptive comparisons (not part of the verdict; two-sided Fisher exact):
- Same runtime, same drug, calibrated version of the same cell line (A12 control b, 10/10 EOS): 1/10 vs 10/10, p = 1.19 × 10⁻⁴ (the pre-stated 0/10 vs 10/10 reference value was 1.08 × 10⁻⁵). Against A12 b + c together (20/20): p = 7.0 × 10⁻⁷.
- llama.cpp Q8_0, same uncalibrated Source: Rapamycin 0/4 (p = 1.0 vs 1/10); Celecoxib + Rapamycin 0/8 (p = 1.0). llama.cpp 0/8 vs calibrated D3 24/24: p = 9.5 × 10⁻⁸ (as stated in A13.2).
- Capped-draw profiles: llama.cpp uncalibrated Rapamycin capped draws (n = 4) median 2,927 distinct / 1,163 repeated genes (ranges 2,029–3,185 / 904–1,952); `transformers` capped draws (n = 9) 2,963 / 1,129 (2,863–3,200 / 889–1,230).
- Scope: one Source (one cell line built two ways), one drug under `transformers`. The A12 controls and A13 were run in separate batches (A12 interleaved with tissue Sources; A13 a single Source), with different seed blocks; the early stop of draw 0 shows that the uncalibrated Source can end below the cap (2/56 in the llama.cpp 14-drug panel).
