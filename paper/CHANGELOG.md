# Changelog

Version history for the manuscript and the public repository. The running draft log also sits at the top of `paper/MANUSCRIPT.md`. Release tags are annotated and are not moved.

## v0.20.1 — 2026-12-08

Text only. The crossed two-way bootstrap caveat is stated once, in §3.4. §2.1 describes the procedure and points to §3.4. §4.1 keeps a one-clause pointer and does not restate 96.9% or the width of the interval. No number changed. Availability cites release tag v0.20.1.

## v0.20 — 2026-12-08

The pre-registered compound ranking is reported as a PASS on all four pre-registered conditions (Spearman ρ = 0.208, 119 compounds, perm p = 0.011, drug-level 95% CI [0.022, 0.386]) that is not separable from a magnitude-only predictor. A post hoc crossed two-way sensitivity, resampling the 119 compounds and, independently, the 16 scoring-draw indices (16 clusters), has a 95% CI of [−0.010, 0.393]. With only 16 clusters the interval is wide; 96.9% of replicates are positive. It does not overrule the pre-registered verdict.

Termination results are together: §3.1 Q8_0, §3.2 BF16 GGUF termination, §3.3 the official BF16 checkpoint under `transformers`. Ranking is §3.4. Prefix salvage is §3.5. The BF16 GGUF ranking comparison sits in §3.4. The convention→termination claim uses “induces”. Figure scripts are renamed to match figure numbers. Availability cites release tag v0.20.

## v0.19.1 — 2026-12-08

The abstract ranking sentence said the draw-clustered 95% CI [−0.010, 0.393] includes zero, so the pre-registered lower-bound bar was missed, and the discussion was aligned to that reading. v0.20 corrects that overcorrection: the interval is a post hoc sensitivity and does not overrule the pre-registered PASS. Availability cited release tag v0.19.1.

## v0.19 — 2026-12-08

Termination became §3.1. Figures were renumbered by first citation in the body. The Amendment 12 tissue verdict (capped in 19/20, partial) was restored in the abstract beside the 10/10 and 10/10 controls. Added the draw-clustered PRIMARY bootstrap (`paper/scripts/primary_draw_cluster_bootstrap.py`, `paper/data/primary_draw_cluster_bootstrap.json`, `paper/data/primary_per_draw_sigpred.npz`). Availability cited release tag v0.19.

## v0.18 — 2026-12-08

Title and abstract reframed around Source construction convention. Uncalibrated SW 900 termination count corrected to terminated in 0/8. Landmark citation set to the technical report [4, §A.3.2]. Fig. 3B (that version’s numbering) SW 900 aligned to the pooled Tahoe Source, 483/530. Availability cited release tag v0.18.

## v0.17.1 — 2026-12-07

Figure label layout in Fig. 1 and Fig. 2A/2D. No number or text changed. Availability cited release tag v0.17.1.

## v0.17 — 2026-12-07

One descriptive paragraph pooling Amendments 12 and 13 within `transformers`: low-similarity Sources 2/30 EOS against high-similarity Sources 20/20. Low-similarity τ range corrected to 0.20–0.28. Availability cited release tag v0.17.

## v0.16 — 2026-12-07

Amendment 13: the uncalibrated DepMap SW 900 Source under Hugging Face `transformers`, 1/10 EOS, verdict “reproduces under `transformers`”. Added `paper/scripts/a13_summary.py`, `paper/data/a13_summary.json`, and `hf_transformers_check_a13/`.

## v0.15 — 2026-12-07

Cross-runtime context for Amendment 12 added as descriptive, post hoc statistics. Added `paper/scripts/a12_context_stats.py` and `paper/data/a12_context_stats.json`.

## v0.14 — 2026-12-07

Author block completed. Amendment 12 added: termination-only spot-check of the official BF16 checkpoint under Hugging Face `transformers`. The bulk of the data and code files in the public repository are those of commit `c5d9a91`.

Earlier drafts (v0.1–v0.13) are recorded in the manuscript header and in `paper/VERIFICATION.md`.
