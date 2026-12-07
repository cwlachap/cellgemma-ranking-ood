# Independent evaluation of CellGemma e4b (manuscript v0.2)

Target: bioRxiv preprint. Author: Copeland Lachapelle (independent researcher; no institutional affiliation).

## Contents

| Path | What |
|---|---|
| `MANUSCRIPT.md` | Current draft (v0.2): ranking + silent failure + prefix + convention |
| `MANUSCRIPT_v0.1_limitation_note_20261205.md` | Previous limitation-only draft (kept; not deleted) |
| `VERIFICATION.md` | Claim-by-claim verification for v0.2 |
| `VERIFICATION_v0.1_20261205.md` | v0.1 verification table |
| `figures/` | Fig1–Fig7 as PNG (300 dpi) and PDF |
| `data/` | `master_draws.csv`, `source_table.csv`, `stats_summary.json`, `new_sections_stats.json`, fig stats |
| `scripts/` | Reproducible pipeline (`run_all.sh` ≈ 30 s) |
| `scripts/v0.1_frozen/` | Snapshot of the v0.1 figure scripts |
| `scripts/reverify_upstream.sh` | Independent re-runs of BICR6 scorer, prefix salvage, convention audit into `reverify/` |
| `reverify/` | Byte-compared re-run outputs (2026-12-05: all identical to stored originals) |

## Regenerate

```bash
cd paper/scripts
bash run_all.sh
# optional, slow (needs a Python with safetensors for the BICR6 decoder):
# PY_SAFETENSORS=/path/to/python bash reverify_upstream.sh
```

## Figure map (v0.2)

1. Pipeline schematic (where termination fails)
2. Compound ranking on BICR6 (119 compounds)
3. Termination by Source baseline
4. Output length and duplication
5. Composition + construction-convention benchmark
6. Rescue attempts (depletion / transforms)
7. Prefix salvage (capping is a symptom)

## Scope note

Every generation in this paper used the community **Q8_0** GGUF of CellGemma e4b via **llama.cpp**. The BF16 / Hugging Face checkpoint was not run.
