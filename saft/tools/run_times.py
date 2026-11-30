"""run_times.py: wall time of each run that produced the results of this folder, from logs/launch_times.txt.

Every heavy run of this folder was launched by a command that first appended "<date> <time> launch <script>" to
logs/launch_times.txt and, when the run ended, "<date> <time> end <script>". The wall time includes loading and
compiling the Julia packages. The number of threads is that of the launch command (THREADS below). A script run
more than once is counted once, with its last run, which wrote the results.

Run from this folder (Python standard library only):
    python -I -X utf8 tools/run_times.py
Writes CSV/run_times.csv.
"""
import csv
import os
from datetime import datetime

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
THREADS = {"PE_bin_density.jl": 8, "density_tolerance.jl": 1, "PE_bin_scan.jl": 8, "eval_scan.jl": 8,
           "choose_bin.jl": 8, "psat_check.jl": 8, "store_candidates.jl": 1, "verify_bin.jl": 8, "fig_data.jl": 8,
           "term_contributions.jl": 8}
LABEL = {"PE_bin_density.jl": "Density-only estimation", "density_tolerance.jl": "Density tolerances",
         "PE_bin_scan.jl": "Scan", "eval_scan.jl": "Evaluation of the scan", "choose_bin.jl": "Refinement and choice",
         "psat_check.jl": "Vapor pressure", "store_candidates.jl": "Database rows", "verify_bin.jl": "Verification", "fig_data.jl": "Vapor-pressure curves",
         "term_contributions.jl": "Contributions of the terms"}

starts, runs = {}, {}
with open(os.path.join(ROOT, "logs", "launch_times.txt"), encoding="utf-8") as f:
    for line in f:
        parts = line.split()
        if len(parts) < 4:
            continue
        t = datetime.strptime(parts[0] + " " + parts[1], "%Y-%m-%d %H:%M:%S")
        kind, script = parts[2], parts[3]
        if kind == "launch":
            starts[script] = t
        elif kind == "end":
            t0 = starts.pop(script)
            runs[script] = (LABEL.get(script, script), script, THREADS.get(script, ""), t0.isoformat(), t.isoformat(),
                            round((t - t0).total_seconds() / 60, 1))   # a later run replaces an earlier one
assert not starts, f"runs without an end: {sorted(starts)}"
rows = list(runs.values())
with open(os.path.join(ROOT, "CSV", "run_times.csv"), "w", encoding="utf-8", newline="") as f:
    f.write("# Wall time of each run of this folder (launch to end, loading and compiling included), from logs/launch_times.txt, by tools/run_times.py\n")
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["run", "script", "threads", "launched", "ended", "wall_min"])
    w.writerows(rows)
    total = round(sum(r[-1] for r in rows), 1)
    w.writerow(["All runs", "", "", "", "", total])
for r in rows:
    print(f"{r[0]:32s} {r[1]:24s} {r[2]!s:>2} threads {r[5]:7.1f} min")
print(f"All runs: {total} min = {total / 60:.1f} h; written CSV/run_times.csv")
