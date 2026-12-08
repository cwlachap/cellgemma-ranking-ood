#!/usr/bin/env bash
# Regenerate every table, statistic and figure for the v0.2 manuscript. Read-only on all experiment folders.
# (The v0.1 scripts are frozen in scripts/v0.1_frozen/. Upstream re-runs of the BICR6 scorer, prefix-salvage and
#  convention-audit analyses are in reverify_upstream.sh; they are slow and are not part of this script.)
set -euo pipefail
cd "$(dirname "$0")"
python3 build_master_draws.py > ../data/build_master_draws.log
python3 stats.py > ../data/stats_log.txt
python3 verify_tahoe_shares.py
python3 build_source_table.py > ../data/source_table.log
python3 recompute_tau_one_path.py > ../data/tau_one_path.log   # single-code-path tau for every Source (needs prompt JSONL + Tahoe parquet)
python3 stats_new_sections.py > ../data/new_sections_stats.log
python3 a12_summary.py > ../data/a12_summary.log   # A12 HF transformers spot-check counts from hf_transformers_check/results.jsonl (no model needed)
python3 a12_context_stats.py > ../data/a12_context_stats.log   # A12 cross-runtime context (descriptive, post hoc)
python3 a13_summary.py > ../data/a13_summary.log   # A13 uncalibrated SW 900 under transformers, from hf_transformers_check_a13/results.jsonl (no model needed)
python3 abstract_wordcount.py > ../data/abstract_wordcount.log   # abstract length check (rule in the script docstring)
python3 fig1_schematic.py
python3 fig2_ranking.py                 # -> Fig6_compound_ranking
python3 fig2_termination.py          # -> Fig2_termination_by_baseline
python3 fig3_length_duplication.py   # -> Fig3_length_and_duplication
python3 fig5_composition_convention.py  # -> Fig4_composition_and_convention
python3 fig5_rescue.py               # -> Fig5_rescue_attempts
python3 fig7_prefix_salvage.py       # -> Fig8_prefix_salvage
python3 fig8_lambda_sweep.py          # -> Fig7_lambda_sweep_both_spaces (reads data/lambda_sweep_both_spaces.csv)
python3 primary_draw_cluster_bootstrap.py  # CI from paper/data/primary_per_draw_sigpred.npz
echo "all done"
