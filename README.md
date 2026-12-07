# cellgemma-ranking-ood

Independent evaluation of Google DeepMind’s **CellGemma e4b** (community Q8_0 GGUF on llama.cpp): silent non-termination when the baseline `Source:` is off the fine-tuning distribution, a one-sided nearest-Tahoe-line Kendall τ construction screen, and a thin secondary compound-ranking signal on the BICR6 L1000 plate.

Manuscript draft: [`paper/MANUSCRIPT.md`](paper/MANUSCRIPT.md)  
Figure / stats regeneration: [`paper/scripts/run_all.sh`](paper/scripts/run_all.sh) (see [`paper/VERIFICATION.md`](paper/VERIFICATION.md))

## What’s in this repo

| Path | Contents |
|------|----------|
| `paper/` | Manuscript, figures, figure/stat scripts (`paper/scripts/run_all.sh`), derived tables (`paper/data/`), audits and responses, `VERIFICATION.md` |
| `oral_identity_test/`, `ribo_depletion_test/`, `tissue_culture_transform/`, `a6_panel/`, `reproduction_check/`, `dok_fix/`, `dok_readiness/`, `two_arm/results/` | Raw completion JSONL (one record per generation, `stop_type` copied verbatim from llama-server), prompts, composition CSVs and the runner scripts that wrote them |
| `bicr6/` | BICR6 L1000 inputs (`bicr6_truth_l1000_level3.npz`, signatures, instinfo, prompts), completions, scorers; `bicr6/fullplate/` frozen full-plate scorer, outputs, landmark-978 and λ-sweep scripts |
| `dok_fix/tahoe_dmso_linear1543_50lines.parquet` | Tahoe DMSO reference (47 lines despite the file name) used for nearest-line τ |
| `fullprec_control/` | Amendment-11 BF16 GGUF control: prompts, completions, scores |
| `two_arm/` | `PROTOCOL.md`, the dated pre-amendment protocol copies (`PROTOCOL_before_*.md`), analysis and runner code |
| `prefix_salvage/` | Prefix-salvage analysis |

`bash paper/scripts/run_all.sh` rebuilds the per-draw table, Source table, one-path τ recompute, all figures and their statistics from files in this repository; no GPU or weights needed.

## What is not included

- **CellGemma model weights / GGUF files.** Get `google/cellgemma-e4b` (Hugging Face; Google terms) and `galinilin/cellgemma-e4b-GGUF` (Q8_0, BF16).
- **ExpressionDecoder files** (`decoders/l1000/model.safetensors`, `mean_delta_global.json`, `config.json`, and the Tahoe Mean Global JSON). These are Google's files and are not redistributed; `paper/VERIFICATION.md` lists the sha256 of the copies used. Decoder-dependent scripts (`bicr6/fullplate/score_*.py`, `lambda_sweep_both_spaces.py`, `paper/scripts/reverify_upstream.sh`) need them plus `safetensors`; set `CELLGEMMA_TAHOE_MDG` to the Tahoe Mean Global JSON for `two_arm/src/*` and `paper/reverify/dok_convention/*`. Their outputs are archived.
- **The CellGemma technical report** (third-party; cited, not redistributed).
- **Large raw matrices** (LINCS Level 3 GCTX, GEO soft files, CELLxGENE downloads, DepMap dumps); public accessions are in the manuscript Methods.
- **GPU server logs** and local machine paths.
- **The D3 runner script** (not retained; its completions are included with the same schema).
- **Development version-control history.** This repository is a post-analysis export; pre-registration is self-attested through the dated `PROTOCOL_before_*.md` copies (see manuscript §2.4).
- Note: `bicr6/fullplate/protocol_reconcile/reconcile_oracle112.py` is truncated in the archive and does not run; no reported number depends on it.

## License

Code and scripts: MIT (see `LICENSE`).  
Manuscript text, figures and the author's derived data tables: CC BY 4.0 (see `LICENSE-CC-BY`).  
Model completions are outputs of CellGemma; use of the model is governed by its own terms. Inputs derived from public datasets (LINCS L1000, Tahoe-100M, DepMap, CELLxGENE, GEO) remain subject to those datasets' terms and citation requirements.

## Citation

Preprint citation and archive DOI will be added on posting. Until then, cite this repository and `paper/MANUSCRIPT.md`.

Author: Copeland Lachapelle (independent researcher).
