#!/usr/bin/env bash
# Independent re-runs of the three upstream analyses used in v0.2, into paper/reverify/ (never writes into the experiment folders).
# Then byte-compares every output with the stored originals. Run 2026-12-05: all outputs byte-identical (see VERIFICATION.md).
# The BICR6 scorer needs safetensors; on this box it was run with /workspace/oral-cytokine-map/.venv/bin/python.
set -euo pipefail
R="$(cd "$(dirname "$0")/../.." && pwd)"; V=$R/paper/reverify; PY=${PY_SAFETENSORS:-python3}  # needs numpy, scipy, pandas, safetensors
mkdir -p $V/bicr6_rescore $V/dok_convention $V/prefix_salvage_rerun/tables $V/prefix_salvage_rerun/figs
(cd $V/bicr6_rescore && $PY $R/bicr6/fullplate/score_fullplate.py $V/bicr6_rescore/out > run.log 2>&1)
sed "s#OUT = R + 'dok_convention_audit/'#OUT = R + 'paper/reverify/dok_convention/'#" $R/dok_convention_audit/audit.py > $V/dok_convention/audit_rerun.py
sed "s#OUT=R+'dok_convention_audit/'#OUT=R+'paper/reverify/dok_convention/'#" $R/dok_convention_audit/length_bracket.py > $V/dok_convention/length_bracket_rerun.py
(cd $V/dok_convention && python3 audit_rerun.py > run.log 2>&1 && python3 length_bracket_rerun.py > lb.log 2>&1)
cp $R/prefix_salvage/*.py $V/prefix_salvage_rerun/
(cd $V/prefix_salvage_rerun && python3 arm_truth.py && python3 arm_tissue.py && python3 arm_bridge.py && python3 summarize.py && python3 figs.py) > $V/prefix_salvage_rerun/run.log 2>&1
for f in summary.json per_compound.csv oracle_cross_dose.csv generation_qc.csv; do cmp $R/bicr6/fullplate/results_fullplate_119x16/$f $V/bicr6_rescore/out/$f && echo "same bicr6 $f"; done
for f in benchmark_47_lines_loo.csv similarity_before_after.csv platform_factor_by_length_decile.csv length_exponent_bracket.csv; do cmp $R/dok_convention_audit/$f $V/dok_convention/$f && echo "same dok $f"; done
for f in $R/prefix_salvage/tables/*; do cmp $f $V/prefix_salvage_rerun/tables/$(basename $f) && echo "same prefix $(basename $f)"; done
