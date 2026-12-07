# paper/: tissue-vs-culture termination failure in CellGemma (draft)

- `MANUSCRIPT.md`: full first draft (scope: termination failure only).
- `VERIFICATION.md`: every brief number against its reproduced value, with corrections.
- `figures/`: Fig1–Fig5 as 300-dpi PNG and vector PDF.
- `scripts/`: one script per figure, plus `build_master_draws.py`, `stats.py`, `build_source_table.py`, `verify_tahoe_shares.py` and `common.py`.
- `data/`: generated tables (`master_draws.csv` has 3,460 unique draws, 3,433 standard-protocol; `source_table.csv`) and statistics JSON.

Regenerate everything with `bash scripts/run_all.sh`. It runs in about 25 s, needs python3 with pandas, numpy, scipy and matplotlib, and only reads the experiment folders. Nothing outside `paper/` is modified.
