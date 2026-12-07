# Number verification log (2026-12-05)

Every number in MANUSCRIPT.md was regenerated from the raw files by `scripts/run_all.sh`. The table below lists each figure from the brief, the value we reproduced, and where it comes from. **Rows marked CORRECTED differ from the figure given in the brief or in earlier chat.**

| Claim in brief | Reproduced value | Status | Source |
|---|---|---|---|
| SW 900 stopped 6/6 in oral identity test | 6/6 (median 673 tokens, 336 signed genes) | verified | oral_identity_test/completions_oral_identity.jsonl → data/stats_summary.json E1 |
| Tissue capped 41/42 | 41/42 capped, 1/42 EOS (GSE211630 Celecoxib d0, 533 tok) | verified | same |
| ~1,200 duplicate genes per draw | median 1,153, range 699–1,411 (repeated-gene mentions, sign ignored) | verified (rounded value in brief) | same |
| Lung and skin fail as badly as oral | non-oral 0/18 vs oral 1/24, Fisher p = 1.0 | verified | same |
| Tissue 14–31% ribosomal | 13.5–30.8% (lung AT2 is 13.5%) | CORRECTED (lower bound) | oral_identity_test/source_composition.csv |
| up to ~9% MT | 0.0–8.9% | verified | same |
| Tahoe ~2% ribo, ~1% MT | 47-line median 2.29% (1.14–4.05%) ribo, 0.83% (0.50–1.92%) MT; SW 900 2.05% / 1.01% | verified, made precise | scripts/verify_tahoe_shares.py (file named "50lines" holds 47 lines) |
| Ribo/MT depletion did not restore stopping, ~43/102 | 43/102 run; oral 1/31, skin 3/8, SW 900 4/4 | verified; skin nuance added | ribo_depletion_test/completions_ribo_depletion.jsonl |
| 7/120 transformed vs 0/24 untransformed, p = 0.60 | 7/120 vs 0/24, Fisher p = 0.601 | verified | tissue_culture_transform/completions_tissue_culture.jsonl + E1 |
| combo and requantify 1/24 each | 1/24 each | verified | same |
| SW 900 anchors 6/6 in same run | anchor 6/6 and SW900_k20single 6/6 | verified | same |
| One stop emitted 11 tokens; two after thousands of tokens | 11 tokens (5 genes); 4,410 and 5,189 tokens (306 / 520 repeats) | verified | same |
| Nearest-line similarity "moved 0.17 → 0.28" | **Not a movement.** 0.17–0.28 is the *range* across Sources. Originals were 0.171–0.276; transformed variants 0.173–0.278; all depleted and transformed variants 0.157–0.284. Nothing moved toward 0.43. | CORRECTED | data/source_table.csv |
| ~0.43 associated with clean stopping | In the 22-Source DOK diagnostic set, all capping Sources had τ ≤ 0.398 and all terminating Sources τ ≥ 0.426. Post hoc. | verified, labelled post hoc | dok_fix/source_nearest_line_diagnostics.csv |
| renorm_curve is a no-op on Source | Confirmed by BUG_AUDIT.md: Source byte-identical, MG 986–995/1000 shared | verified | tissue_culture_transform/BUG_AUDIT.md |
| testE: anchor_SW_900_tahoe cap 17.7% (n = 79) | After removing exact duplicate records and adding later runs: 47/535 capped (8.8%) across all standard runs. testE's n = 79 counted dok_fix/diag twice. | CORRECTED (dedup) | decoder_fix/testE_cap_rates_bybaseline.csv vs data/master_draws.csv |
| testE: uncorrected anchor_SW_900 96.6% (n = 59) | 54/56 capped = **96.4%**. testE counted 3 smoke2 rows that duplicate sw900_truth. | CORRECTED (dedup) | same |
| testE: DOK hybrid w0.5 25% cap | 8/32 = 25% | verified | dok_fix/prelim_hybrid/completions_dok_prelim.jsonl |
| testE: every patient profile 100%, n = 6 each | 100% capped, but **n = 3 each** (12 total). smoke2 duplicates sw900_truth. | CORRECTED (n) | two_arm/results/ |
| testE: every prompt-format variant 100% | 10/10 capped, but run **on DOK only, n = 2 each**, not on tissue | verified; scope limited | dok_fix/diag/ |
| BICR6 works fine | 2,063/2,064 EOS over **119** compounds (brief said ~110) | verified / CORRECTED count | bicr6/completions_bicr6_{rdkit,fullplate}.jsonl |
| (new) Hs 766T (Tahoe) termination | 178/448 = 39.7%, per-drug 0/32 to 32/32 | added; tempers the claim | a6_panel/completions_a6_panel.jsonl |
| (new) model-card example prompt | caps 5/5 sampled + 1/1 greedy on our stack | added; tempers the claim | reproduction_check/reproduction_completions.jsonl |
| (new) duplication is not tissue-specific | in-distribution capped draws median 1,598 repeats vs tissue capped 1,111 | added | data/fig3_stats.json |
| Model card "describes tissue-agnostic use" | The card does not use the word. It lists "Cross-Condition Generalization: … diverse donor or tissue contexts" and states no Source constraint. Verified on the live gemma.ai copy 2026-12-05. | REPHRASED | reproduction_check/hf_README.md line 409 |
| "Google's inference docs" | Only the HF card and its gemma.ai copy were checked. No separate inference docs or technical report were reviewed. | NOT VERIFIED; flagged in §4.2 | — |
| RTX 4070 Ti SUPER | Recorded in project notes (oral_finetune_assess/REPORT.md), not logged per draw | stated as such | — |

## Not reproduced / not used
- The BICR6 ranking result (Spearman 0.208) is not used in the paper, per scope. Only BICR6 termination rates are used.
- No CMap, chemoprevention or 34-compound results appear.
