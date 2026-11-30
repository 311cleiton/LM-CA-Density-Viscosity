# Imports the parameter sets of the saft folder of p03-viscosity, byte for byte, with their SHA-256 checksums:
#   CSV/parameter_sets.csv  the seven groups with every criterion evaluated (../saft/tools/parameter_sets.jl, whose log
#                           must report that all its checks passed);
#   CSV/scan_eval.csv       every scan fit within the second density tolerance, with its evaluation (eval_scan.jl):
#                           eligibility, class of X, kappa_T against Bergua et al., parameters;
#   CSV/promising.csv       the refined sets within the kappa_T tolerance at every point (choose_bin.jl).
# The other scripts of this folder then read only their own files. CSV/import_provenance.csv lists the copies.
#
# Run from this folder:
#   julia tools/import_parameter_sets.jl > logs/import_parameter_sets.log
using SHA, Dates

const HERE = normpath(joinpath(@__DIR__, ".."))
const SAFT = normpath(joinpath(HERE, "..", "saft"))
println("================ IMPORT OF THE PARAMETER SETS: entropy_scaling (p03-viscosity) ================")
println(now())
ok_all = true
check(ok, what) = (global ok_all &= ok; println(ok ? "  ok       " : "  PROBLEM  ", what); ok)

check(occursin("All checks passed: true", read(joinpath(SAFT, "logs", "parameter_sets.log"), String)),
      "../saft/logs/parameter_sets.log: all checks passed")
prov = String[]
for (f, note) in (("parameter_sets.csv", "the seven groups with every criterion evaluated (saft/tools/parameter_sets.jl)"),
                  ("scan_eval.csv", "scan fits within the second density tolerance with their evaluation (saft/eval_scan.jl)"),
                  ("promising.csv", "refined sets within the kappa_T tolerance at every point (saft/choose_bin.jl)"))
    src, dst = joinpath(SAFT, "CSV", f), joinpath(HERE, "CSV", f)
    mkpath(dirname(dst))
    h1 = bytes2hex(open(sha256, src))
    # copy only when the copy differs (another script of this folder may be reading it)
    (isfile(dst) && bytes2hex(open(sha256, dst)) == h1) || cp(src, dst; force = true)
    h2 = bytes2hex(open(sha256, dst))
    check(h1 == h2, "CSV/$f is a byte-for-byte copy of ../saft/CSV/$f (SHA-256 $(h1[1:16])...)")
    push!(prov, join([f, "saft/CSV/" * f, h1, string(filesize(dst)), note], ","))
end
open(joinpath(HERE, "CSV", "import_provenance.csv"), "w") do io
    println(io, "# Files imported from the saft folder by tools/import_parameter_sets.jl on ", Dates.today(),
            "; source relative to p03-viscosity")
    println(io, "file,source,sha256,bytes,note")
    foreach(l -> println(io, l), prov)
end

lines = filter(l -> !isempty(strip(l)) && !startswith(l, "#"), readlines(joinpath(HERE, "CSV", "parameter_sets.csv")))
hdr = split(lines[1], ",")
col(r, n) = split(r, ",")[findfirst(==(n), hdr)]
groups = [col(r, "group") for r in lines[2:end]]
check(groups == ["0", "A", "A2", "B", "C2", "D", "E"], "the groups are 0, A, A2, B, C2, D, E: $(join(groups, ", "))")
println("\nGroups and the criteria they fail:")
for r in lines[2:end]
    println("  ", rpad(col(r, "group"), 3), " meets every criterion: ", rpad(col(r, "meets_all_criteria"), 6), " ",
            col(r, "criteria_failed"))
end
nscan = count(l -> !isempty(strip(l)) && !startswith(l, "#"), readlines(joinpath(HERE, "CSV", "scan_eval.csv"))) - 1
nprom = count(l -> !isempty(strip(l)) && !startswith(l, "#"), readlines(joinpath(HERE, "CSV", "promising.csv"))) - 1
check(nscan == 4049, "scan_eval.csv: $nscan fits within the second tolerance (4,049 expected)")
check(nprom == 14, "promising.csv: $nprom refined sets within the kappa_T tolerance (14 expected)")
println("\nAll checks passed: ", ok_all)
