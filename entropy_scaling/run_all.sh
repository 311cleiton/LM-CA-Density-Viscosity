#!/bin/sh
# Runs every step of this folder in order and records the wall time of each step in CSV/run_times.csv (start, end and
# seconds, including the loading and compiling of the Julia packages). Logs in logs/. Single-threaded Julia, except the
# check across the scan (8 threads).
# Run from this folder (Git Bash), after ../saft/tools/parameter_sets.jl:
#   sh run_all.sh
set -e
PY=${PY:-python}   # Python 3, standard library only
out=CSV/run_times.csv
mkdir -p CSV logs figs
echo "# Wall time of each step of run_all.sh on the laptop of logs/machine_info.log, including loading and compiling the Julia packages" > $out
echo "step,log,started,ended,wall_s" >> $out
step() {
    name=$1; log=$2; shift 2
    s=$(date +%s); st=$(date +%Y-%m-%dT%H:%M:%S)
    "$@" > logs/$log 2>&1
    e=$(date +%s); en=$(date +%Y-%m-%dT%H:%M:%S)
    echo "$name,$log,$st,$en,$((e - s))" >> $out
    echo "$name: $((e - s)) s"
}
step extract_visc extract_visc.log julia --project=xlsx_env tools/extract_visc.jl
step extract_bergua extract_bergua.log julia tools/extract_bergua.jl
step machine_info machine_info.log julia --project=julia_env tools/machine_info.jl
step import_parameter_sets import_parameter_sets.log julia tools/import_parameter_sets.jl
step ES_inputs es_inputs.log julia --project=julia_env ES_inputs.jl
step ES_fit es_fit.log julia --project=julia_env ES_fit.jl
step ES_curves es_curves.log julia --project=julia_env ES_curves.jl
step ES_theory es_theory.log julia --project=julia_env ES_theory.jl
step verify_es verify_es.log julia --project=julia_env tools/verify_es.jl
step sensitivity_fallback sensitivity_fallback.log julia --project=julia_env tools/sensitivity_fallback.jl
step scan_pressure_effect scan_pressure_effect.log julia -t 8 --project=julia_env tools/scan_pressure_effect.jl
step groups_summary groups_summary.log $PY -I tools/groups_summary.py
# (the figures of the analysis report, tools/fig_es.py, are not part of this repository)
echo "checks:"
grep -H "All checks passed" logs/extract_bergua.log logs/import_parameter_sets.log logs/es_inputs.log logs/es_fit.log logs/es_curves.log logs/es_theory.log logs/verify_es.log logs/scan_pressure_effect.log logs/groups_summary.log
