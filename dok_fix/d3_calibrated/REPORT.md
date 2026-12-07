# D3 — Calibrated DepMap SW 900 termination panel

**Date:** 2026-12-06. Standard protocol on Q8_0 llama-server (AUICope), seed index 61, tag `D3_calibrated_sw900`.
**Source:** `anchor_SW_900_depmap_tahoecal` (Tahoe-platform-calibrated DepMap SW 900).
**Drugs:** Celecoxib and Rapamycin at 5.0 µM × 12 draws each = **24** new generations.

| Set | EOS / n | Rate | Wilson 95% CI |
|---|---|---|---|
| D3 new | **24/24** | 1.000 | [0.862, 1.000] |
| Prior diag (same Source) | 2/2 | 1.000 | — |
| Combined | **26/26** | 1.000 | [0.871, 1.000] |

By drug (D3): {'Rapamycin': '12/12', 'Celecoxib': '12/12'}. Median tokens (D3): 759.

Uncalibrated DepMap SW 900 in the paper: 2/56 EOS (3.6%). Calibration converts that to near-certain termination under this protocol.
