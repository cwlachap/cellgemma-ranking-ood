#!/usr/bin/env bash
# Regenerate every table, statistic and figure for the manuscript. Read-only on all experiment folders.
set -euo pipefail
cd "$(dirname "$0")"
python3 build_master_draws.py > ../data/build_master_draws.log
python3 stats.py > ../data/stats_log.txt
python3 verify_tahoe_shares.py
python3 build_source_table.py > ../data/source_table.log
python3 fig1_schematic.py
python3 fig2_termination.py
python3 fig3_length_duplication.py
python3 fig4_composition.py
python3 fig5_rescue.py
echo "all done"
