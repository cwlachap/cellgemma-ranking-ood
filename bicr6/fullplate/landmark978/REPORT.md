# A3 Landmark-978 sensitivity (BICR6 C1-FP) — updated after audit-2 diagnostics

**Date:** 2026-12-06 (America/New_York). No new GPU generations — re-score of existing 119×16 completions. Post-hoc relative to Amendment-9 (pre-registered on the 11,923-gene decoder space).

## Landmark list
- **Source:** `bicr6/geneinfo_beta.txt`, rows with `feature_space == landmark` (LINCS 2020 beta).
- **Listed:** 978. **In GENES:** 965. **Missing (13):** AARS, EPRS, SKIV2L, TSTA3, WRB, HIST2H2BE, KIAA0100, KIAA0355, KIF1BP, FAM57A, WDR61, HIST1H2BK, H2AFV.

## Signature intersection
- Full decoder space: **521** of 892 GSE26549 genes (274 up / 247 down; `direction` is binary ±1).
- Landmark ∩ GENES: **49** (32 up / 17 down).

## C1-FP results

| Statistic | Landmark-978 | Full space (paper) |
|---|---|---|
| PRIMARY ρ | **0.028** | 0.208 |
| PRIMARY null p95 / perm p | 0.154 / 0.38 | 0.150 / 0.011 |
| PRIMARY drug CI | [−0.157, 0.210] | [0.022, 0.386] |
| SECONDARY ρ | **0.190** | 0.306 |
| SECONDARY CI | [0.004, 0.365] | [0.139, 0.457] |
| Cross-dose oracle ρ (n=113) | **0.310** (null p95 0.155, perm p 0.0003) | 0.383 |
| Oracle precondition | **MET** | MET |
| **VERDICT (post hoc)** | **C1-FP FAIL** | C1-FP PASS |

One capped draw among the 1,904 scoring-set generations is included in the mean-over-16 residual (same as the frozen full-space scorer).

## MDG dilution diagnostics
On the signature gene set S, median ‖MDG[S]‖ / ‖δ̂[S]‖ across 119 compounds:
- **Full space:** 5.20 (MDG norm 9.18; median residual norm 1.77)
- **Landmark space:** **8.74** (MDG norm 2.60; median residual norm 0.30)

MDG dominates the PRIMARY vector more strongly when S is the 49-gene landmark intersection.

## λ sweep (`lambda_sweep.csv`)
`rev(λ·MDG + δ̂)` Spearman vs `rev(truth)` for λ ∈ {0, 0.05, …, 1.0}:

- **Full:** λ=0 → 0.306; λ=1 → 0.208 (gradual attenuation).
- **Landmark:** λ=0 → **0.190**; λ=0.05 → **0.065**; λ≥0.10 → ~0.02–0.04 (flat near zero).

The landmark collapse is **not** a smooth monotone decline across [0, 1]; it is an **immediate cliff** once any MDG weight is added. Spearman(λ, ρ_landmark) = −0.09 because the series is flat after λ≥0.05. SECONDARY (λ=0) is the space-robust construction; PRIMARY (λ=1) is not.

## Interpretation
Landmark-space oracle is sound (ρ=0.310), so PRIMARY's landmark FAIL is a real fail of the MDG-inclusive construction on a measurable axis — not an untestable axis. Combined with the ratio and λ-sweep: **the residual-only score is weakly positive and space-robust; the pre-registered MDG-inclusive PRIMARY construction is space-dependent.**
