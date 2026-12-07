# cellgemma-ranking-ood

Independent evaluation of Google DeepMind’s **CellGemma e4b** (community Q8_0 GGUF on llama.cpp): silent non-termination when the baseline `Source:` is off the fine-tuning distribution, a one-sided nearest-Tahoe-line Kendall τ construction screen, and a thin secondary compound-ranking signal on the BICR6 L1000 plate.

Manuscript draft: [`paper/MANUSCRIPT.md`](paper/MANUSCRIPT.md)  
Figure / stats regeneration: [`paper/scripts/run_all.sh`](paper/scripts/run_all.sh) (see [`paper/VERIFICATION.md`](paper/VERIFICATION.md))

## What’s in this repo

| Path | Contents |
|------|----------|
| `paper/` | Manuscript, figures, figure scripts, archived CSV/JSON, audits |
| `bicr6/fullplate/` | PRIMARY/SECONDARY scorers, landmark-978 sensitivity, λ-sweep scripts (decoder weights not included) |
| `dok_fix/` | Termination / construction-convention experiment summaries |
| `fullprec_control/` | Amendment-11 BF16 GGUF control notes |
| `prefix_salvage/`, `two_arm/` | Supporting analysis summaries |

## What is not included

- CellGemma model weights / GGUF files (download from Hugging Face / community releases)
- ExpressionDecoder `safetensors` (required only for decoder-dependent scripts; see manuscript)
- Large raw matrices (LINCS Level 3, GEO soft, DepMap dumps) — public accessions are listed in Methods
- GPU serving logs beyond the BF16 control notes

## License

Code and scripts: MIT (see `LICENSE`).  
Manuscript text and figures: CC BY 4.0 (see `LICENSE-CC-BY`).  
Third-party materials (e.g. `paper/refs/cellgemma-report.pdf`) remain under their original terms.

## Citation

Preprint citation and archive DOI will be added on posting. Until then, cite this repository and `paper/MANUSCRIPT.md`.

Author: Copeland Lachapelle (independent researcher).
