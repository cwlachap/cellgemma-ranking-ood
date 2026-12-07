# Two-arm CellGemma comparison: run package

Design and pre-registered criteria: `PROTOCOL.md`.

## What is in here
- `prompts/prompts_<baseline>.jsonl`: 18 prompts per baseline (14 drugs at 5.0 uM + erlotinib/celecoxib at 0.5 and 0.05 uM).
  Baselines: DOK_lenadj (primary DOK), DOK_fpkm (sensitivity), anchor_NCI-H596, anchor_SW_900,
  LP181919_pooled, PVL196296_LesionA/B/C.
- `inputs/drug_panel.json`: drug list, SMILES, doses.
- `inputs/progression_signature.csv`: GSE26549 progression signature (p < 0.01, 892 genes).
- `inputs/tahoe_measured/`: Tahoe measured pseudobulk DE for NCI-H596 and SW 900 x 14 panel drugs x 3 doses,
  plates pooled, residualized against the panel mean (`residual_lfc`).
- `src/run_two_arm.py`: stdlib-only, resumable runner against llama-server. `run_all.bat` (Windows) / `run_all.sh`.
- `src/analyze_two_arm.py`: concordance, random-drug null, split-half ceiling, anchor accuracy vs measured.

## Run on the Windows RTX 4070 Ti SUPER PC
1. Copy this `two_arm` folder to the PC (it does not contain the model).
2. Start the server (CUDA build of llama.cpp, galinilin Q8_0 GGUF):
   `llama-server -hf galinilin/cellgemma-e4b-GGUF:Q8_0 --port 8080 -c 16384 -ngl 99`
   (or `-m <path>\cellgemma-e4b-Q8_0.gguf`). Do not use `--parallel` > 1 with `-c 16384` on 16 GB.
3. Smoke (2 generations): `python src\run_two_arm.py --draws 1 --baselines DOK_lenadj anchor_SW_900 --drugs Celecoxib`
4. Full design: `run_all.bat`  (= `python src\run_two_arm.py --draws 8`)
   Optional dose arm: `run_all.bat --doses "5.0 uM" "0.5 uM" "0.05 uM"`
5. Copy `results\completions.jsonl` back, then `python src\analyze_two_arm.py`.

## Box (CPU) status
The box has no GPU (8 vCPU Xeon, 15 GB RAM). llama.cpp b12977 CPU: prompt processing about 105 tok/s
(4143-token prompt about 40 s); generation about 1.7-2.75 tok/s, with the machine also loaded by other processes.
Too slow for the full design, so the full run belongs on the PC.

## Runtime estimate (PC figures are not measured; box figures are measured)
Box smoke (CPU, 8 vCPU, shared load): DOK_lenadj / Celecoxib 5.0 uM / seed 11, n_predict 4096.
4096 generated tokens in 1352 s = **3.03 tok/s generation**, and it stopped at the 4096 limit (no end token).
Prompt: 4143 tokens, about 40 s at about 105 tok/s.

Published llama.cpp figures for an RTX 4070 Ti SUPER with 8B-class Q8_0 models: about 49-71 tok/s generation
(Phoronix/OpenBenchmarking 70.8 tok/s; other listings 48.6-58.7). CellGemma is Gemma 4 E4B in an 8.58 GB Q8_0 file,
so 40-70 tok/s is the planning range.

| generated tokens per draw | box CPU @ 3 tok/s | PC @ 40 tok/s | PC @ 70 tok/s |
|---|---|---|---|
| 4096 (lower bound: smoke hit cap) | ~23 min | ~1.7 min | ~1.0 min |
| 8192 (runner cap) | ~45 min | ~3.4 min | ~2.0 min |

Full design = 7 baselines x 14 drugs x 8 draws = 784 generations:
- PC: about 13-22 h if draws end near 4096 tokens; about 26-45 h if they run to 8192.
- Box CPU: about 12-25 days. Not usable.
Reduced option: 4 draws instead of 8 halves this (the split-half ceiling then uses 2 vs 2 draws).
