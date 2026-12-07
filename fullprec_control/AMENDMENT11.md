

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
