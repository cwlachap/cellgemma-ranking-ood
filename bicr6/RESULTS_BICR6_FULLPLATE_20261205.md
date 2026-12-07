# BICR6 full-plate reversal-ranking test (Amendment 9 / C1-FP): results

Written 2026-12-05 ~02:53 EST (America/New_York). Scoring only after generation finished; PROTOCOL.md was not amended.
Frozen scorer: `bicr6/fullplate/score_fullplate.py` (sha256 3cf9271d…0824af), written under A9.10 before any full-plate result was seen. Prior A7 verdicts (B1 pass / B2 fail on the 10-drug RDKit arm) are not revised.

## Inputs (sha256 identical on the box and AUICope)
| File | Rows / draws | sha256 |
|---|---|---|
| `prompts_bicr6_rdkit.jsonl` | 119 prompts | `54ae755deb753babf057d55a81244f326d4ffe6d5db925b0277668c942b0d21d` |
| `completions_bicr6_rdkit.jsonl` | 10 primary × draws 0–15 reused | `1ad5439b737aa407137aba97b2236cc9e4f880bb3e7ac53f15d362cb41ad388c` |
| `completions_bicr6_fullplate.jsonl` | 109 secondary × 16 draws = **1744/1744** | `9c47206c69bb835daa05a0a74db5d467dead1501589593645e7f97dd6509df19` |

Generation (AUICope PID 29484): `run_bicr6.py --prompts prompts_bicr6_rdkit.jsonl --tier secondary --draws 16 --workers 4 --out completions_bicr6_fullplate.jsonl`. Wall ~5457 s (~1.5 h). EOS 1743/1744 (99.95%); one `limit` at 8192 tokens (trifluoperazine draw 4). All 119 compounds have a complete draw prefix of 16. Confirmatory draw count = yes (A9.7 ≥ 8).

## Headline (C1-FP)
| Component | Value | Clears? |
|---|---|---|
| **PRIMARY** Spearman (MDG + mean residual vs truth reversal) | **0.208** | |
| Null p95 (20k perm, seed 20261204) | 0.150 | **yes** (perm p = 0.011) |
| Drug-level bootstrap 95% CI (10k, seed 20261205) | **[0.022, 0.386]** | **yes** (LB > 0) |
| Fisher-z 95% CI | [0.027, 0.375] | |
| Magnitude M1 (`\|\|resid\|\|_2`) | 0.051 | primary > M1 |
| Magnitude M2 (pred SD) | 0.129 | primary > M2 |
| Paired bootstrap CI (P − M1) | [−0.039, 0.350] | includes 0 (reported) |
| Paired bootstrap CI (P − M2) | [−0.134, 0.287] | includes 0 (reported) |
| Cross-dose oracle (n = 113) | **0.383** vs null p95 0.154 | **yes** (perm p < 0.0001) |
| Oracle CI | [0.200, 0.543] | |
| **VERDICT** | | **C1-FP PASS** |

All four A9.5 conditions hold on the PRIMARY vector: (1) agree > 0 and > null p95; (2) agree strictly exceeds M1 and M2 point estimates (paired CIs reported; both include 0); (3) cross-dose oracle clears its own bar; (4) drug-level CI lower bound > 0.

## Secondary / tertiary (explicitly NOT eligible as the result)
| Spec | rho | null p95 | perm p | drug CI |
|---|---|---|---|---|
| SECONDARY residual-only vs truth | **0.306** | 0.152 | 0.0003 | [0.139, 0.457] |
| TERTIARY residual vs (truth − MDG) | 0.343 | 0.151 | 0.00015 | [0.176, 0.489] |
| Paired CI (S − M1) | [0.041, 0.470] | | | excludes 0 |

Residual-only is stronger than primary and its advantage over M1 is bootstrap-significant. Per A9.4 / A9.5 that is a pre-declared secondary hint, not a pass criterion. Primary already passes, so this is confirmatory of the same direction rather than a specification flip.

## Oracle / validity (A9.7)
- Cross-dose oracle: **0.383** over **n = 113** compounds (alternate QC-passing well nearest on log dose; ties → higher dose). Clears null p95 0.154. A9 listed 112 and named bortezomib as single-dose; the frozen scorer finds 4 QC-passing wells of bortezomib at the same 20.1074 µM dose, so it is included. Six true single-QC-dose compounds remain excluded from the oracle only: atorvastatin, BRD-K76674262, YM-155, anguidine, emetine, epirubicin.
- Mean-of-other-doses oracle: 0.333 (also clears).
- DMSO leave-one-out simulated-replicate oracle (optimistic): median 0.724, P(pass) = 1.0.
- CellGemma primary restricted to the oracle's 113 compounds: 0.169 (below the oracle, as expected).
- **Validity precondition met.** C1-FP is a real test of the model, not descriptive-only.

## Continuity with A7 (10 primary compounds, draws 0–15 only)
| | A7 published (32 draws) | This run (16 draws, same draws 0–15) |
|---|---|---|
| Primary | 0.418 | 0.479 |
| Secondary | 0.794 | 0.588 |
| M1 | 0.309 | 0.321 |
| Primary null p95 | 0.552 | 0.552 |

The A7 primary-10 subset still fails its own n = 10 null (0.479 < 0.552). That does not reopen A7; it shows the A7 fail was a power / n problem, which is exactly why A9 existed. Fresh 109 alone: primary 0.148 (below its null p95 0.159), secondary 0.272.

## Subsample curve (primary; median over 200 random subsets)
| n | median | p05 | p95 |
|---|---|---|---|
| 10 | 0.258 | −0.310 | 0.697 |
| 20 | 0.220 | −0.143 | 0.543 |
| 50 | 0.208 | 0.028 | 0.373 |
| 80 | 0.200 | 0.098 | 0.303 |
| 119 | 0.208 | — | — |

Stabilizes near ~0.21 from n ≈ 50 onward. Matches A9.9's prior expectation of primary agreement in the 0.1–0.3 range.

## Descriptive (no pass/fail)
- EOS rate over all 119 × 16 draws: **99.95%**; median tokens 633.
- Median Pearson(δ_pred, truth) over 119: **0.100** vs MDG **0.091**; shuffled-drug null of the median p95 = 0.107. CellGemma beats MDG on **85/119** drugs. Exact top-1 (own truth best of 119): **1**. This is the A7 B1 statistic at full-plate n — informational only; C1-FP is the ranking test.
- Truth-side confound M3 (SD(truth) vs rev(truth)): 0.512 — measured reversal still partly tracks plain effect size, which is why beating M1/M2 matters.
- Draws-only bootstrap 95% CI (footnote, understates uncertainty): [0.128, 0.255].

## Interpretation against A9.9 prior
Primary 0.208 sits inside the stated prior band (0.1–0.3), clears the n = 119 null, and beats both magnitude comparators on the point estimate. It is **not** the ≥ 0.4 surprise that would have made reversal scoring of the 34 candidates strongly defensible on its own. The lower CI bound is only 0.022, so the positive result is real but thin. Secondary residual-only at 0.306 with a CI that excludes 0 is the stronger signal and was pre-declared; it does not change the primary verdict but supports that drug-ordering information exists in the residual once MDG compression is removed.

## Files
- Scorer outputs: `bicr6/fullplate/results_fullplate_119x16/` (`summary.json`, `per_compound.csv`, `generation_qc.csv`, `oracle_cross_dose.csv`)
- Completions: `bicr6/completions_bicr6_fullplate.jsonl` (mirrored from AUICope)
- Self-test (A7×32, pre-generation): `bicr6/fullplate/selftest_primary10_32draw/` (verdict DESCRIPTIVE ONLY — oracle failed at n = 9; not this test)

## Verdict
**C1-FP PASS.** CellGemma's predicted progression-signature reversals rank the 119 QC-passing BICR6 compounds in the same direction as measured L1000 truth (Spearman 0.208, drug CI [0.022, 0.386]), above the permutation null and above magnitude-only comparators, with a valid cross-dose oracle (0.383). The effect is modest and the paired magnitude CIs include zero; residual-only secondary is stronger (0.306). A7's 10-drug ranking fail stands unchanged and is explained by underpowering.
