# Round 5: repository code review of cwlachap/cellgemma-ranking-ood (manuscript v0.10)

## Status and corrections to prior audit files

Supersedes `cellgemma_manuscript_audit.md` (v0.3), `cellgemma_v05_audit_and_drafts.md` (v0.5), `cellgemma_v08_audit_round3.md` (v0.8) and `cellgemma_v09_audit_round4.md` (v0.9).

**Two statements in earlier audit files were wrong and reached the manuscript. Both originate with the auditor, not the author:**

1. **v0.5 file** said the cross-dose oracle "bounds reliability from below, making the disattenuated value conservative." The sign is inverted; it is anti-conservative. Corrected in the v0.8 file; now corrected in the manuscript.
2. **v0.9 (round-4) file** said "the magnitude-mediated path is weak, because ||residual||_2 itself has no association with measured reversal", estimating the mediated contribution at ~0.02 (10% of PRIMARY). **That estimate used the wrong norm.** The repository's own `primary_vs_residual_magnitude.json` contains `resid_l2_on_signature_genes_vs_truth_rev = 0.186` (p = 0.042), which the manuscript does not report. Using the signature-restricted norm — the stronger correlate of rev(PRIMARY) at 0.459 — the mediated contribution is 0.459 x 0.186 = **0.085, about 41% of the observed 0.208**, not 10%. See finding 4. The round-4 draft replacement text should not be used as written.

Three rounds of auditor-suggested text have now needed correction (disattenuation sign, the 4,096 identity, this mediation estimate). All three were text proposed without data access. That is a systematic limitation of text-only review, not a coincidence.

## What was done

Cloned `https://github.com/cwlachap/cellgemma-ranking-ood` (commit `fdfcf31`, 104 MB) and verified at three layers.

**Layer 1 — per-draw recount.** 51 manuscript claims recomputed independently from `paper/data/master_draws.csv` (3,484 rows; 3,457 standard after the 27 documented exclusions, which reconciles exactly). **48 matched exactly**; the three apparent failures were two auditor filter errors plus finding 6 below.

Verified exactly: pool 3,457 = 2,799 + 658; every capped draw at exactly 8,192 tokens; E1 SW 900 6/6, tissue 1/42, oral 1/24, non-oral 0/18; E1 SW 900 median 673 tokens / 336 signed / 3.5 repeats / max 14; the single E1 tissue termination (GSE211630, Celecoxib, 533 tokens, 266 signed, 1 repeat); tissue capped median 2,934 distinct genes, range 2,685-3,397; BICR6 2,063/2,064, flat median 643; scoring set 1,904 -> 1,903, flat median 637, per-compound median 633, median 11 repeats; E5 SW 900 411/448, Hs 766T 178/448, Erlotinib 8/32, Celecoxib+Rapamycin 63/64 and 25/64; uncalibrated DepMap 2/56 and **0/8 drug-matched**; calibrated 26/26; D3 24/24; NCI-H596 0/3; DOK 1/36 and 0/15; hybrid 24/32; E4 7/120 with all five variant and all three tissue breakdowns; E3 1/31, 3/8, 4/4; tissue aggregate 201 draws / 12 terminations / 189 caps; in-distribution caps 318 median 1,598 vs tissue 1,111; the 11-token draw identified as skin `requant_len` + Rapamycin; patient profiles 0/12. Recomputed tests: Fisher p = 5.7e-7, 9.55e-5, 0.601, 9.51e-8; Mann-Whitney p = 1.1e-24.

**Layer 2 — tau correlations recomputed** from `paper/data/source_table.csv`: Spearman(eos_rate, nearest_tau) = **0.4670, p = 6.8e-5** (manuscript 0.47, 6.8e-5); Spearman(eos_rate, ribo_in_top1000) = **0.0157, p = 0.90** (manuscript 0.02, 0.90); 67 variants; 43 tissue Sources at tau 0.157-0.284; max capping tau 0.398. All exact.

**Layer 3 — ranking artifacts vs prose.** Every ranking number in the manuscript matches `paper/reverify/bicr6_rescore/out/summary.json`, `paper/data/landmark978_sensitivity.json` and `paper/data/primary_vs_residual_magnitude.json` to the reported precision: PRIMARY 0.2076 / null p95 0.1498 / perm p 0.0112 / CI [0.022, 0.386]; SECONDARY 0.3063 / 0.0003 / [0.139, 0.457]; M1 0.0506, M2 0.1295; paired CIs [-0.039, 0.350] and [-0.134, 0.287]; oracle 0.3831, n = 113, CI [0.200, 0.543]; median Pearson 0.0996 vs 0.0909; 85/119; top-1 = 1; 521 signature genes; A7 subset 0.479 vs null 0.552; subsample n=10 median 0.258, p05 -0.310; landmark PRIMARY 0.0277, SECONDARY 0.1897, oracle 0.3100; MDG/residual ratios 5.196 and 8.736; lambda sweep 0.306 -> 0.231 -> 0.224 (decoder) and 0.190 -> 0.065 -> 0.025 (landmark); VERDICT strings "C1-FP PASS" and "C1-FP FAIL". **The prose transcribes the computation faithfully.**

## Code quality (credit where due)

`bicr6/fullplate/score_fullplate.py` is better than most published scoring code:

- `assert list(z['genes']) == GENES` — the truth file's gene order is asserted identical to the decoder's. This is exactly the gene-alignment failure mode the round-1 audit flagged as potentially invisible and fatal; the assert forecloses it.
- Signature genes are mapped by symbol through `GIDX`, not by position.
- The drug-level bootstrap reuses one resample index per iteration across all statistics, so the paired difference CIs are genuinely paired.
- The permutation null standardises ranks then permutes, which is the correct Spearman permutation.
- SHA-256 hashes of the completion and prompt files are recorded in `summary.json`.
- The verdict logic encodes the oracle validity precondition and a minimum-draw gate.
- Deduplication key is `(baseline, pert, concentration, seed, sha1(content))`, exactly as section 2.9 describes.

## Findings requiring action

### 1. The rho = 0.47 table covers 355 of 3,457 draws, and the exclusion is mechanical, not principled (blocking)

`source_table.csv` has 67 rows summing to **355 draws**. `build_source_table.py` assembles it from five upstream composition CSVs tied to E1, E3, E4 and the dok_fix diagnostics. The inclusion criterion is therefore **"a composition CSV exists for this Source"** — an artifact of project history, not a scientific rule. Omitted:

- **Hs 766T — 448 draws, 39.7% termination, high tau.** The Source that makes the screen one-sided. Section 3.2.2 states it is built identically to the SW 900 anchor from Tahoe DMSO controls, so there is no principled barrier to computing its tau. Its omission runs in the direction that inflates rho.
- **BICR6 — 2,064 draws, 99.95% termination.** Here there is a defensible reason (its Source is built in L1000 space on a different scale convention, so nearest-Tahoe-line tau may be incommensurable) — but it should be stated.
- `DOK_tahoecal_SW900hybrid_w0.5` (32 draws, 24 eos), the card example (0/5), NCI-H596, and all four patient profiles (0/12).

The manuscript's phrase "across 67 Source variants with at least one standard draw" reads as complete and is not. **Required:** state the inclusion criterion in section 2.5, and report rho with Hs 766T included as a sensitivity analysis. rho = 0.47 is the evidence base for section 4.4's recommendation.

Related naming split: `mix_DOKtahoecal_SW900tahoe_w0.5` (source_table, n = 1, eos = 1, tau = 0.426) versus `DOK_tahoecal_SW900hybrid_w0.5` (master_draws, n = 32, 24 eos). If these are the same Source, the table's n and rate are wrong; if not, the 32-draw Source is missing. Either way **the 0.426 boundary currently rests on a single draw.**

### 2. The tau column is stitched from four upstream computations, and four of its six inputs are absent (important)

`build_source_table.py` draws `nearest_tau` from four different files: `oral_identity_test/source_composition.csv` (E1 — and for SW 900 specifically it substitutes a *different column*, `self_tau_SW900`, because that file's "nearest" excluded self), `ribo_depletion_test/variant_composition.csv` (E3), `tissue_culture_transform/variant_composition.csv` (E4), and `dok_fix/source_nearest_line_diagnostics.csv` (`max_kendall`). Of these, **only the dok_fix file is in the repository**; the E1, E3 and E4 composition files and `ribo_depletion_test/followup_composition.csv` are absent, as is the Tahoe reference `dok_fix/tahoe_dmso_linear1543_50lines.parquet`.

Consequences: (a) the script cannot run from a clone; (b) the tau values for all 43 tissue Sources — the entire low-tau arm of the correlation — trace to code and data not published; (c) the round-4 "shared genes" comparability concern is now concrete, because the values are not produced by one code path and nothing in the repo shows that each upstream script used the same 47-line reference and the same gene-intersection rule. The script's own docstring still says "50 Tahoe DMSO line Sources", which section 2.5 corrected to 47.

### 3. "Every Source with tau <= 0.398 capped" is contradicted by the repository (important)

Section 3.2.4 states this absolutely. In `source_table.csv`, two Sources of the 22-member DOK diagnostic set sit below the gap and terminated: `anchor_SW_900` (tau = 0.243, 2/56) and `DOK_lenadj_corr` (tau = 0.257, 1/32). These are the same 2/56 and 1/36 reported in section 3.2.2, so the sentence contradicts the paper's own Results.

Also in that table: `skin_epidermis_keratinocyte__a_ribo_removed`, tau = 0.232, **2/2 terminations**. A tissue Source at low tau that stopped in every draw (n = 2, and inside the disclosed skin 3/8). The one-sided screen is sound pooled across draws (189/201) but has a visible Source-level exception.

### 4. An unreported number materially weakens the magnitude exoneration (important; revises round-4 item 1)

`paper/data/primary_vs_residual_magnitude.json`, decoder space:

| quantity | value |
|---|---|
| PRIMARY vs ||residual||_2 (M1 quantity) | 0.384 |
| PRIMARY vs ||residual|| restricted to signature genes | 0.459 |
| M1 vs truth reversal | 0.051 (p = 0.59) |
| **signature-restricted norm vs truth reversal** | **0.186 (p = 0.042)** |

The manuscript reports the 0.459/0.479 correlations with rev(PRIMARY) but **not** the 0.186 association with truth. With it, the mediated contribution is 0.459 x 0.186 = **0.085, roughly 41% of the observed 0.208** — not the ~10% the round-4 audit asserted from the global norm. In landmark space the same quantity is **-0.074**, so the path collapses there, consistent with landmark PRIMARY ~ 0.

The deflationary reading is therefore more defensible than round 4 claimed, and the number that supports it is already in the repository. It must be reported.

### 5. The ceiling ratio uses mismatched compound sets; the scorer computed the matched one (important)

`summary.json` contains `cellgemma_primary_on_oracle_112` = **0.169** — PRIMARY restricted to the oracle's 113 compounds, computed by the frozen scorer precisely so the comparison would be like-for-like. The manuscript instead divides PRIMARY on 119 compounds (0.208) by the oracle on 113 (0.383), giving 0.54. The matched ratio is **0.169/0.383 = 0.44**, and the attenuation-corrected value is 0.169/sqrt(0.383) = **0.27** rather than 0.34.

### 6. "repeats = 4,096 - distinct" is exact for only 394 of 658 capped draws (minor but factual)

Signed-gene counts among capped draws take 27 distinct values over **2,654-4,096** (median 4,096; 593 within +/-5; 4 below 4,000). The identity that holds universally (0 violations in 658) is `repeats = signed - distinct`. The 4,096 form fails for 40% of capped draws, usually by ~2 genes, at most by 1,442. Section 2.1's "each signed gene costs two model tokens" is therefore not universal: a draw with 2,654 signed genes in 8,192 tokens averages 3.1 tokens per gene, implying some emitted symbols are not single vocabulary tokens. The complementarity argument survives because it is exact in `signed`.

### 7. Pre-registration cannot be verified from git history (important)

The repository has **two commits, both titled "Initial commit"**, authored by "Cursor Agent" at 2026-12-06 19:03 EST and 2026-12-07 00:04 UTC. No development history exists. There is no commit from when `PROTOCOL.md` amendments were written or `score_fullplate.py` was frozen.

This is not evidence that pre-registration did not happen; it means the published artifact provides none either way, and the route proposed in rounds 1-4 is unavailable. Either publish the original working repository's history, or state plainly in section 2.4 that the pre-registration is self-attested via dated file backups.

### 8. Availability claims are false as written, and the frozen scorer is not executable (blocking for deposition)

Section 6 states "Raw completions (JSONL, one record per generation, with seed, prompt hash, stop type and full text) are in each experiment folder." **There are no .jsonl files in the repository**, and the experiment folders that `build_master_draws.py` reads (`oral_identity_test/`, `ribo_depletion_test/`, `tissue_culture_transform/`, `a6_panel/`, `reproduction_check/`) are absent. The README's "What is not included" list does not mention raw completions either.

Also absent: `bicr6_truth_l1000_level3.npz`, `prompts_bicr6_rdkit.jsonl`, both BICR6 completion files, `bicr6_signatures.tsv`, `instinfo_bicr6.tsv`, and the ExpressionDecoder weights (gitignored). And `score_fullplate.py` hardcodes `R = Path('/workspace/clinical-cellgemma')` for the signature CSV, a path outside the repository. So the frozen scorer is published but cannot be run by anyone.

Consequence for the audit: **`stop_type` is read from the JSONL (`r.get('stop_type')`), not derived in any published code.** The mapping from llama.cpp's response to `eos`/`limit` lives in the unpublished generation scripts. The single most load-bearing field in the paper remains unverified; the layer-1 recount inherits it.

### 9. Minor

Signed-gene counting is `t[:1] in '+-'` — ASCII only, while the manuscript prose renders down-genes with U+2212. The counts (signed ~ 4,096 for capped draws) imply the model emits ASCII hyphens, but Methods should state the literal characters, since a U+2212 output would be silently dropped.

## Draft replacement text

**(a) Section 3.1, ceiling ratio** — replacing the "simple ratio" sentences:

> The frozen scorer also reports PRIMARY restricted to the oracle's 113 compounds (`cellgemma_primary_on_oracle_112` in `summary.json`), which is the like-for-like comparison: ρ = **0.169**. Against the oracle's 0.383 that is a ratio of **0.44**, and an attenuation-corrected ρ of 0.169/√0.383 ≈ **0.27**. (Using the 119-compound PRIMARY of 0.208 against the 113-compound oracle gives 0.54 and 0.34, but the compound sets differ.) Because the cross-dose oracle treats genuine dose–response biology as measurement noise, it underestimates reliability, so both figures are anti-conservative.

**(b) Section 3.1, magnitude paragraph** — replacing the concluding sentences:

> Restricting the norm to the signature genes raises the association with rev(PRIMARY) to 0.459 (decoder) and 0.479 (landmark); that restricted norm is itself associated with measured reversal at ρ = 0.186 (p = 0.042) in the decoder space and −0.074 (p = 0.43) in the landmark space. Taking the decoder-space values, the implied mediated contribution is 0.459 × 0.186 ≈ 0.085, about 41% of PRIMARY's observed 0.208 — so a substantial minority, though not the majority, of PRIMARY's agreement with truth is attributable to residual magnitude on the signature genes. The global norm carries no such path (M1 vs truth = 0.051, p = 0.59). This is consistent with PRIMARY's non-separability from M1/M2, with SECONDARY outperforming PRIMARY, and with PRIMARY's loss of signal on the thin landmark axis, where the mediating association itself vanishes. We treat it as descriptive: these are post hoc correlations on 119 compounds and the chain estimate is a heuristic.

**(c) Section 3.2.4** — replacing the gap sentence:

> In the DOK diagnostic set, every Source with τ ≤ 0.398 capped in at least 30 of every 32 draws — the only terminations below the gap are the uncalibrated DepMap SW 900 Source (2/56) and DOK_lenadj_corr (1/32) — and every Source with τ ≥ 0.426 terminated in every draw. The boundary itself rests on single-draw Sources on both sides and was identified post hoc.

**(d) Section 2.1 / 3.2.3 / Fig. 4B** — replace "repeats = 4,096 − distinct" with:

> repeats = signed − distinct, and signed is close to but not always 4,096 under the 8,192-token cap (median 4,096, range 2,654–4,096 across 658 capped draws), so the two counts are complements of the draw's own signed-gene total.

**(e) Section 6** — the availability paragraph must be rewritten to match what is actually published, and the README's "What is not included" list extended to name raw completions, the BICR6 truth `.npz`, the prompt and completion JSONL, the L1000 signature metadata, and the upstream composition CSVs.

## What remains unverifiable, and what would close it

Unverifiable now: the `stop_type` derivation; everything upstream of `master_draws.csv`; the tau values for the 43 tissue Sources; and every ranking statistic as a *computation* (the prose-to-artifact transcription is verified, the artifact-to-data step is not, because the truth matrix, completions and decoder are absent).

To close it: publish the completion JSONL and the generation script that writes `stop_type`; publish `bicr6_truth_l1000_level3.npz`, `prompts_bicr6_rdkit.jsonl` and the L1000 metadata; replace the hardcoded `/workspace/clinical-cellgemma` path with a repo-relative one; add the E1/E3/E4 composition CSVs and the Tahoe reference parquet; and either ship the decoder weights or document the exact Hugging Face artifact plus a checksum so a third party can reconstruct them.

## External sources used across all five rounds

- CellGemma, DeepMind model page: https://deepmind.google/models/gemma/cellgemma/
- CellGemma technical report (PDF): https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf
- google/cellgemma-e4b model card: https://huggingface.co/google/cellgemma-e4b
- Repository reviewed: https://github.com/cwlachap/cellgemma-ranking-ood @ fdfcf31
