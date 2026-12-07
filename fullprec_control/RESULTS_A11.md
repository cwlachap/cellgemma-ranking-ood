# Amendment 11 results: BF16 GGUF control (A11.T / A11.R)

Written 2026-12-05 (America/New_York). Every number below is regenerated from
`completions_A11T_termination.jsonl` (63), `completions_A11R_ranking.jsonl` (80),
matched Q8 draws in `bicr6/completions_bicr6_rdkit.jsonl` (draws 0–7), E1 / master_draws /
reproduction_check references, and the frozen L1000 decoder (`decoder_l1000_np.py`).
Machine-readable: `score_A11.json`, `A11R_jaccard_pairs.csv`, `A11R_reversal_BF16_vs_Q8.csv`.

Serving: `llama-server -m cellgemma-e4b-BF16.gguf -c 16384 -ngl 99 --parallel 1` on AUICope
(RTX 4070 Ti SUPER). Sampler identical to the paper (T 0.7 / top_k 64 / top_p 0.95 / stop `<turn|>` /
n_predict 8192). **Not** Hugging Face `transformers` BF16.

Wall (from `run_all.log`): A11.T 11:18–~13:32 EST; A11.R finished 13:53:21 EST; DONE.

---

## A11.T Termination

| Endpoint | BF16 | Q8 reference | Notes |
|---|---|---|---|
| SW900_tahoe EOS | **6/6** | 6/6 (E1) | Fisher p = 1.0 |
| Pooled E1 tissue (7 baselines) EOS | **0/42** | 1/42 (E1) | Fisher p = 1.0 |
| DOK_lenadj_corr EOS | **0/6** | 1/32 (master); uncal pooled 1/36 | |
| Hs_766T_tahoe_k20_v2 EOS | **3/6** | 25/64 Celecoxib/Rapamycin in a6 | BF16 rate 0.50 vs Q8 0.39; descriptive |
| card_example EOS | **0/3** | 0/5 sampled | |

Per-baseline BF16: {"DOK_lenadj_corr": "0/6", "GSE211630_normal_epi": "0/6", "Hs_766T_tahoe_k20_v2": "3/6", "SW900_tahoe": "6/6", "TS_lung_AT2": "0/6", "TS_lung_basal": "0/6", "TS_tongue_basal": "0/6", "TS_tongue_squamous": "0/6", "card_example_A549_Panobinostat": "0/3", "gingiva_keratinocyte_normal": "0/6", "skin_epidermis_keratinocyte": "0/6"}

### Pre-declared "quantization matters" triggers (A11.2)

| Trigger | Fired? |
|---|---|
| Tissue EOS ≥ 6/42 **and** Fisher p < 0.05 vs Q8 1/42 | **No** (0/42; p = 1.0) |
| DOK EOS ≥ 3/6 while Q8 uncal ≤ 1/36 | **No** (0/6) |
| SW900 EOS ≤ 3/6 | **No** (6/6) |

**A11.T verdict:** `BF16_REPRODUCES_Q8_TERMINATION`. BF16 reproduces the Q8 termination pattern. Soften the manuscript's Q8_0-only caveat **for termination under BF16 GGUF / llama.cpp**. HF `transformers` BF16 remains untested.

---

## A11.R Ranking (10 A7 primaries × 8 draws)

| Endpoint | Value | Bar / notes |
|---|---|---|
| EOS rate | **80/80** | QM if ≤ 70/80 → **not fired** |
| Matched pairs (drug, draw) vs Q8 | **80/80** | from `bicr6/completions_bicr6_rdkit.jsonl` draws 0–7 |
| Seed match / prompt_sha match | **80/80** / **80/80** | seed index 11 both arms |
| Median signed-gene Jaccard | **0.440** (mean 0.405; p05 0.066; p95 0.632) | QM if < 0.50 → **FIRED** |
| PRIMARY reversal Spearman BF16 vs Q8 (mean-over-8) | **0.855** | QM if < 0.80 → **not fired** |
| SECONDARY residual-only Spearman BF16 vs Q8 | **0.818** | descriptive |
| BF16 / Q8 PRIMARY vs truth (10 compounds, 8 draws) | 0.467 / 0.430 | descriptive; n=10 underpowered vs C1-FP |

Median Jaccard by drug: {"afatinib": 0.395, "atorvastatin": 0.384, "calcitriol": 0.275, "erlotinib": 0.464, "gefitinib": 0.29, "palbociclib": 0.507, "panobinostat": 0.633, "selumetinib": 0.264, "trametinib": 0.446, "vorinostat": 0.562}

### Pre-declared ranking QM (A11.3)

- Median Jaccard < 0.50: **yes** (0.440)
- EOS ≤ 70/80: **no**
- Reversal Spearman < 0.80 (optional, scored): **no** (0.855)

**A11.R composite:** MIXED: median signed-gene Jaccard 0.440 triggers A11.3 QM (<0.50); EOS 80/80 and PRIMARY reversal Spearman 0.855 clear their bars. Token overlap is imperfect under the same seeds; compound ranking direction agrees.

Same seeds do **not** yield near-identical token lists across Q8_0 vs BF16 (expected under temperature sampling once logits differ), but the progression-signature reversal ranking of the 10 compounds agrees at Spearman 0.855. Ranking at Q8_0 is therefore **not** an obvious quantization artefact on the axis the paper reports; token-level identity is not preserved.

---

## Overall

Termination: BF16 reproduces Q8 pattern (no QM triggers). Ranking: EOS and reversal agreement pass; Jaccard QM trigger fires. Caveat softenable for termination under BF16 GGUF/llama.cpp; ranking not a pure Q8 artefact by reversal, but generations are not near-identical at the token level. HF transformers BF16 still untested.

### What this does / does not allow in the manuscript

- Soften "every draw used Q8_0" for **termination**: BF16 GGUF reproduces the failure.
- Soften for **ranking** carefully: EOS clean; reversal ranking agrees with Q8; token Jaccard is only moderate.
- Keep prominent: this is **BF16 GGUF via llama.cpp**, not the original Hugging Face BF16 checkpoint under `transformers` `generate()`.
