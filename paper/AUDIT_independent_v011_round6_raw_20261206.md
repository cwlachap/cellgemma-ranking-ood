# Round 6: independent verification against published raw data

**Subject:** `cellgemma-ranking-ood` @ commit `831494e` (manuscript draft v0.11)
**Date:** 2026-12-06
**Prior audit rounds:** v0.3 (framing/numerical), v0.5 (+ technical report), v0.8 (round 3), v0.9 (round 4), v0.10 (round 5, repository code review)
**Scope of this round:** re-verification after the v0.11 data release, which published the raw completion JSONL, the runner scripts, the BICR6 truth matrix, the Tahoe line reference and the upstream composition CSVs.

**Standing correction carried forward:** the v0.5 audit file contains an inverted statement about the cross-dose oracle ("bounds reliability from below, making the disattenuated value conservative"). It is anti-conservative. Corrected from v0.8 onward. A second auditor error is corrected in §4 of this document.

---

## 1. What this round verified from raw data for the first time

Rounds 1-4 were text-only. Round 5 reached derived tables. This round reaches the raw records, so three claims that were previously unverifiable are now verified.

### 1.1 `stop_type` provenance — closed

Round 5 flagged `stop_type` as the single most load-bearing field in the paper and noted that `build_master_draws.py` only passes it through (`r.get('stop_type')`), with the deriving code unpublished.

The runner scripts are now published, and every one of them writes `"stop_type": body.get("stop_type")` — llama.cpp's own `/completion` response field, passed through verbatim. There is no author-side classification logic to audit. (`oral_identity_test/run_oral_identity.py:65`, `bicr6/run_bicr6.py:38`, `fullprec_control/run_panel.py:68`, `sw900_tahoe_baseline/run_two_arm_tahoe_baseline.py:81`, `two_arm/src/run_two_arm.py:76`, `dok_readiness/*`, `reproduction_check/run_reproduction.py:55`.)

Independent corroboration across all 3,677 raw completion records:

| check | result |
|---|---|
| distinct `stop_type` values present | `eos` (2,905), `limit` (772) — no `word`, no `none` |
| `limit` records not at 8,192 tokens | 13, all tagged `topdeg1024` at 1,024 (the documented non-standard draws) |
| `eos` records sitting at exactly 8,192 tokens | **0** |

A mis-mapping between `eos` and `limit` cannot produce that pattern, because `tokens_predicted` is recorded independently of `stop_type`.

### 1.2 Record-count reconciliation — closed

3,677 raw records − 143 Amendment-11 BF16 draws (80 ranking + 63 termination, correctly held in a separate pool) − 50 exact duplicate records = **3,484** rows in `paper/data/master_draws.csv`; 3,484 − 27 non-standard-protocol draws = **3,457** standard-protocol draws. Both figures match the manuscript exactly. No relevant records were dropped between the raw files and the per-draw table.

### 1.3 Nearest-Tahoe-line Kendall tau — reproduced end to end

`paper/scripts/recompute_tau_one_path.py` was executed from the published data (the Tahoe reference parquet is now in the repository; `pyarrow` was the only missing dependency). It computes tau for every standard-protocol Source through a single code path, taking each Source gene list from the exact prompt its completions were generated from, matched by recorded prompt hash.

**The four stitched upstream computations are identical to the unified path:** `max_abs_tau_diff_stitched_vs_onepath = 0.0`, `n_tau_diff_gt_0p001 = 0`. The round-5 concern that tau values assembled from four scripts might not be on a common scale is empirically closed rather than argued away.

All five sensitivity values reproduced on an independent machine:

| Source set | n Sources | n draws | Spearman | manuscript |
|---|---|---|---|---|
| stitched 67-row table | 67 | 355 | 0.46696 | 0.47 |
| + Hs 766T | 68 | 803 | 0.48671 | 0.49 |
| all tau-computable, all draws | 83 | 1,389 | 0.42506 | 0.43 |
| all, excluding Hs 766T | 82 | 941 | 0.40433 | 0.40 |
| pooled by byte-identical Source | 73 | 1,389 | 0.35292 | 0.35 |
| pooled, excluding Hs 766T | 72 | 941 | 0.32501 | 0.33 |

The abstract's "ρ = 0.47; 0.35–0.49 under alternative Source sets" is exact. The pooled-by-distinct-Source value (0.353) is the most defensible of these, since it removes the double-counting the manuscript now discloses.

### 1.4 Both cross-dose oracles — reproduced from the truth matrix

Recomputed independently from `bicr6/bicr6_truth_l1000_level3.npz`, `two_arm/inputs/progression_signature.csv`, `bicr6/bicr6_signatures.tsv` and `bicr6/prompts_bicr6_rdkit.jsonl`, with an independently written 20,000-draw permutation null and the manuscript's dose-selection rule (alternate dose nearest on a log scale, ties to the higher dose):

| oracle | reproduced | manuscript |
|---|---|---|
| decoder space (521 signature genes) | **ρ = 0.3831**, n = 113, null p95 = 0.1555, perm p = 1e-4 | 0.383, n = 113, p95 0.154 |
| landmark space (49 signature genes) | **ρ = 0.3100**, n = 113, null p95 = 0.1584, perm p = 7.5e-4 | 0.310, n = 113, p95 0.155 |

This independently verifies C1-FP condition 3 — the validity precondition — in **both** gene spaces. It is what makes the landmark-space PRIMARY failure a genuine failure on a measurable axis rather than an untestable thin axis, which was the open interpretive question raised in round 5.

### 1.5 Gene-space and QC accounting — verified from source

| quantity | reproduced | manuscript |
|---|---|---|
| L1000 decoder gene space | 11,923 | 11,923 |
| progression signature genes | 892 total; 521 present in space | 892; 521 |
| signature direction split in space | 274 up / 247 down | 274 / 247 |
| `direction` coding | values exactly {−1, +1} | "binary ±1" |
| landmarks | 978 listed; 965 present in GENES | 978; 965 |
| signature ∩ landmarks | 49 (32 up / 17 down) | 49 (32 / 17) |
| plate wells / QC | 350 `trt_cp` wells; 328 `qc_pass`=1; 22 fail; 119 unique `cmap_name` | 350 / 328 / 22 / 119 |

## 2. Carried forward from round 5 (re-run against `831494e`)

The 51-claim recount from `paper/data/master_draws.csv` was re-executed and is unchanged: the pool is 3,457 = 2,799 terminated + 658 capped, every capped draw sits at exactly 8,192 tokens, and all termination counts, medians, ranges, the four Fisher exact tests (5.7e-7, 9.55e-5, 0.601, 9.51e-8) and the Mann-Whitney (1.1e-24) reproduce exactly. Details in the round-5 document.

## 3. Status of the nine round-5 findings

| # | Finding | Status |
|---|---|---|
| 1 | rho = 0.47 table covered 355/3,457 draws; exclusion mechanical; Hs 766T omitted | **Closed.** Full sensitivity run and reported (§1.3); BICR6 exclusion now justified in the script docstring as an L1000-space Source not commensurable with Tahoe-convention profiles |
| 2 | tau column stitched from four upstream scripts; four of six inputs absent | **Closed.** One-path recompute agrees to 0.0; all inputs published |
| 3 | "every Source with tau <= 0.398 capped" contradicted by the repository | **Closed, and improved beyond the recommendation.** The text now discloses both sub-gap terminations (2/56 and 1/32) *and* that termination is not universal above the gap (hybrid 25/33, pooled SW 900 483/530, calibrated DepMap 26/26), and resolves the double-labelled hybrid at 33 draws total |
| 4 | signature-restricted norm vs truth (0.186) computed but unreported | **Closed.** Now reports 0.186 (p = 0.042), the ~41% mediated contribution, and the landmark counterpart (−0.074; 0.479 × −0.074 ≈ −0.035) |
| 5 | ceiling ratio used mismatched compound sets | **Closed.** Now reports 0.169 on the oracle's 113 compounds, ratio 0.44, attenuation-corrected 0.27, with the 0.54/0.34 mismatched values given for comparison; propagated to §4.5 |
| 6 | "repeats = 4,096 − distinct" exact for only 394/658 | **Closed.** States the exact identity (repeats = signed − distinct, 0 exceptions in 658) with signed median 4,096, range 2,654–4,096, 593/658 within ±5 |
| 7 | pre-registration unverifiable from git | **Closed by disclosure, beyond the recommendation.** §2.4 now states "This pre-registration is self-attested", lists the protocol-file mtimes, and concedes that mtimes are alterable and that no version-control history exists because the repository was created as a single export |
| 8 | availability claims false; frozen scorer not executable | **Closed.** Raw completions, prompts, runner scripts, BICR6 truth `.npz`, `bicr6_signatures.tsv`, `instinfo_bicr6.tsv`, the Tahoe parquet and the upstream composition CSVs are published; export commit hash recorded; the non-retention of the D3 runner script is disclosed; `common.py` is now repo-relative |
| 9 | `stop_type` derivation unpublished | **Closed** (§1.1) |

## 4. Auditor correction: the direction of the Hs 766T effect

The round-5 document asserted that omitting Hs 766T from the tau table "runs in the direction that inflates rho" and that its inclusion "can only weaken the correlation." **That was wrong.** Including Hs 766T raises rho from 0.467 to 0.487.

The reason: Hs 766T's nearest-line tau is 0.938 — a self-match against its own Tahoe line — and its 39.7% termination rate, while far below the SW 900 anchor, is roughly six times the pooled tissue rate (~6%). It therefore sits as a consistent high-tau / high-rate point rather than a counterexample. The author's sensitivity analysis settled a question the auditor had reasoned about incorrectly.

This is the fourth auditor claim across six rounds to require correction (oracle disattenuation sign; the 4,096 identity wording; the round-4 mediation estimate; this). All four were assertions made without access to the data. The pattern is consistent and should temper the weight given to any audit recommendation that predicts what data will show rather than checking arithmetic already present.

## 5. What remains unverifiable

Only the **prediction side** of the ranking arm. Everything that requires the ExpressionDecoder weights to convert emitted gene lists into expression vectors cannot be checked from the public repository: PRIMARY 0.208, SECONDARY 0.306, M1 0.051 and M2 0.129, the landmark-space 0.028 and 0.190, the lambda sweep, the magnitude correlations, and the entire prefix-salvage analysis.

This is the correct resolution rather than a defect — model and decoder weights are third-party artifacts the author cannot redistribute, and §6 documents how to obtain them. Two observations for readers:

- The **truth side** of the ranking arm is now fully verified (§1.4, §1.5), so a third party holding the decoder can close the remaining gap in a single session: the oracle, gene spaces, compound set and QC accounting all check out, leaving only the reconstruction step.
- The archived scorer outputs were already verified in round 5 to match the manuscript prose exactly, so the unverified link is specifically artifact-to-data, not prose-to-artifact.

## 6. New minor findings

1. **`prompt_file` in `tau_one_path.csv` is not reproducible across runs.** Re-running `recompute_tau_one_path.py` changed that column in 6 of 86 rows while every substantive column — `nearest_tau`, `n`, `eos`, `eos_rate`, `source_hash`, `nearest_line`, `n_shared`, `second_tau`, `n_prompt_hashes`, `n_distinct_sources` — stayed byte-identical, and `tau_one_path_sensitivity.json` was byte-identical in full. The same byte-identical Source appears in several prompt files, so which one is reported depends on filesystem iteration order (e.g. `anchor_SW_900_tahoe` reported `reproduction_check/dose_mu_prompts.jsonl` in the committed artifact and `two_arm/prompts/prompts_anchor_SW_900_tahoe.jsonl` on re-run). Sorting the candidate prompt files before selection would make the column deterministic. Until then this file is a poor candidate for any byte-comparison reproducibility step.
2. **Vestigial `stopped_eos` / `stopped_limit` keys.** 488 records carry these keys with `null` values — legacy llama.cpp fields that the build used no longer returns, superseded by `stop_type`. Harmless, but a reader may assume they were consulted. Either drop them from the schema or note that they are vestigial.
3. **`paper/scripts/v0.1_frozen/verify_tahoe_shares.py` still hardcodes `/workspace/clinical-cellgemma`.** Appropriate for an archived frozen copy, but the README should state that `v0.1_frozen/` scripts are historical and not runnable from a clone.
4. **No draw ever stopped on the stop string.** No record has `stop_type == "word"`, so the configured `stop: ["<turn|>"]` never fired and every termination was an EOS-class stop. §2.1 and §2.9 describe termination as "the model emitted `<turn|>` or `<eos>`"; this can be sharpened.

## 7. Working-tree note

Running `recompute_tau_one_path.py` during verification modified `paper/data/tau_one_path.csv` in the local clone (the `prompt_file` column only, per §6.1). **No commit was made and nothing was pushed.** The session held read-only git access and was on a detached `FETCH_HEAD`, and adding an AI-authored commit with no scientific content to a repository whose commit history is itself disclosed as a single post-hoc export (§2.4) would work against that disclosure. The file was restored with `git checkout --`, leaving the working tree clean and identical to the remote. If these artifacts are to be refreshed, the author should run `paper/scripts/run_all.sh` locally on a branch and commit it under their own authorship.

## 8. Overall assessment

The paper's primary finding — silent non-termination off the fine-tuning Source distribution, with construction convention predicting it in one direction — is now independently verified at every layer the public repository permits: raw records, derived tables, the tau association under six different Source-set definitions, and both validity oracles. The secondary ranking finding is verified on its truth side and on prose-to-artifact fidelity, with the reconstruction step pending third-party access to the decoder.

Across six rounds, roughly 60 findings were raised and the author addressed essentially all of them, in several cases more thoroughly than recommended (findings 3, 7 and the tau sensitivity). Nothing identified in this round blocks preprint deposition.

### Appendix: verification artifacts

Scripts written for this audit are not part of the repository. Checks were:

- recount of 51 manuscript claims from `paper/data/master_draws.csv` (stdlib + scipy);
- raw-record sweep over all 19 completion JSONL files for `stop_type`, `tokens_predicted` consistency and the record-count reconciliation;
- execution of the author's `paper/scripts/recompute_tau_one_path.py` (requires `pyarrow`);
- independent re-derivation of both cross-dose oracles and the gene-space/QC counts from `bicr6/bicr6_truth_l1000_level3.npz`, `bicr6/bicr6_signatures.tsv`, `bicr6/prompts_bicr6_rdkit.jsonl`, `bicr6/geneinfo_beta.txt` and `two_arm/inputs/progression_signature.csv`, with an independently written permutation null.

### External sources used across all six rounds

- CellGemma, DeepMind model page: https://deepmind.google/models/gemma/cellgemma/
- CellGemma technical report: https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf
- google/cellgemma-e4b model card: https://huggingface.co/google/cellgemma-e4b
