# A9 full-plate GPU time estimate (written 2026-12-05 ~01:10 EST, BEFORE generation)

- Compound set: **119** (10 primary reuse draws 0-15 from completions_bicr6_rdkit.jsonl + **109 new** secondary).
- Draws: **16** per new compound → **1,744 generations**.
- Observed BICR6 RDKit throughput (4 parallel slots, EOS ~14.35 s median, ~700 tokens): wall ≈ sum(elapsed)/4 = **~1.7 hours** for 1,744.
- Cap runs are ~137 s (tissue transform); BICR6 L1000 is in-distribution and stopped at EOS in 320/320 prior draws, so the 14 s figure applies.
- Tissue-culture transform job (PID 29588, workers=4) was at 96/132 completions at 00:58 EST; remaining ~36 × 137 s / 4 ≈ **~20 min**. Generation starts after that job exits.
- Total wall from 01:10 EST: ~2 hours. Completes well before the 09:00 EST truncation cutoff in A9.7.
- Cap: no scale-down. Floor of 50 is not binding. Truncation rule (if needed): keep all 119, drop to the largest complete draw prefix ≥ 8.
