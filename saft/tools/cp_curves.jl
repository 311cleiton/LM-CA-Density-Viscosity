# C_P,M AGAINST TEMPERATURE (manuscript v03, second update of 1 December 2026: Fig. 3a and b, the molar heat capacity of
# two sets, with the data of Bergua et al.).
#
# C_p,m of the model, c_p,res of SAFT-VR Mie plus the mole average of Joback's ideal-gas C_p, at the temperatures of
# Bergua et al. (0.1 MPa), by bergua_props of bin_eval.jl, the function behind the slopes of CSV/candidates.csv and
# CSV/typical_sets.csv. Sets: the four parameter sets (CSV/parameter_sets.csv) and set T (CSV/typical_sets.csv, row T1).
# Checks: for the four sets, C_p,m equals CSV/candidates_props.csv (within 1e-4, relative) and the slope CSV/candidates.csv; for set T, the
# slope and the mean RD of C_p,m equal CSV/typical_sets.csv.
#
# Run from this folder:
#   julia --project=julia_env tools/cp_curves.jl > logs/cp_curves.log
# Writes CSV/cp_curves.csv.
include(joinpath(@__DIR__, "..", "bin_common.jl"))
include(joinpath(@__DIR__, "..", "bin_eval.jl"))
using Dates

const HERE = normpath(joinpath(@__DIR__, ".."))
csv(f) = joinpath(HERE, "CSV", f)
println("================ C_p,m AGAINST TEMPERATURE: saft (p03-viscosity) ================")
println(now(), "  Clapeyron ", pkgversion(Clapeyron))
tmpl = make_template()
B = load_bergua()
jb = joback_ideal()

zrow(tab, k) = [column(tab, n)[k] for n in ZNAMES]
ps = read_table(csv("parameter_sets.csv"))
grp = column(ps, "group"; T = String)
typ = read_table(csv("typical_sets.csv"))
tname = column(typ, "name"; T = String)
const SETS4 = ["B", "D", "E", "A2"]
Z = Dict(n => zrow(ps, only(findall(==(n), grp))) for n in SETS4)
kT1 = only(findall(==("T1"), tname))
Z["T"] = zrow(typ, kT1)

cprops = read_table(csv("candidates_props.csv"))
cname = column(cprops, "name"; T = String)
clab = column(cprops, "LMCA"; T = String)
ccp = column(cprops, "Cp_model_J_mol_K")
cand = read_table(csv("candidates.csv"))
candname = column(cand, "name"; T = String)

rows = String[]
worst_cp, worst_slope, worst_rd = 0.0, 0.0, 0.0
for n in vcat(SETS4, ["T"])
    m = model_at(tmpl, Z[n])
    for b in B
        pr = bergua_props(m, b, jb)
        l = replace(b.label, ":" => "_")
        s = slope(b.T, pr.cp)
        rdm = sum(100 .* (pr.cp ./ b.Cp .- 1)) / length(b.T)
        if n == "T"
            global worst_slope = max(worst_slope, abs(s - column(typ, "dCpdT_$l")[kT1]))
            global worst_rd = max(worst_rd, abs(rdm - column(typ, "RDCp_mean_$l")[kT1]))
        else
            k = findall(i -> cname[i] == "bin_$n" && clab[i] == b.label, eachindex(cname))
            @assert length(k) == length(b.T)
            global worst_cp = max(worst_cp, maximum(abs.(pr.cp ./ ccp[k] .- 1)))
            global worst_slope = max(worst_slope, abs(s - column(cand, "dCpdT_$l")[only(findall(==("bin_$n"), candname))]))
        end
        for i in eachindex(b.T)
            push!(rows, @sprintf("%s,%s,%.10f,%.2f,%.6f,%.6f,%.6f", n, b.label, b.x[1], b.T[i], pr.cp[i], b.Cp[i], pr.cpres[i]))
        end
        @printf("set %-2s LM:CA %s: slope of C_p,m %+.4f J/mol/K2 (measured %+.4f), mean RD of C_p,m %+.2f %%\n", n, b.label, s,
                slope(b.T, b.Cp), rdm)
    end
end
@printf("checks: C_p,m of the four sets equal candidates_props.csv within %.1e (relative); slopes within %.1e J/mol/K2 of candidates.csv and typical_sets.csv; mean RD of set T within %.1e %%\n",
        worst_cp, worst_slope, worst_rd)
@assert worst_cp < 1e-4 && worst_slope < 1e-4 && worst_rd < 1e-3    # the CSV files store rounded parameters and properties
open(csv("cp_curves.csv"), "w") do io
    println(io, "# C_p,m of the model (c_p,res of SAFT-VR Mie + Joback's C_p,ig, mole average) and of Bergua et al. (2022) at " *
                "0.1 MPa, by tools/cp_curves.jl; sets B, D, E, A2 (parameter_sets.csv) and T (typical_sets.csv, T1)")
    println(io, "set,LMCA,x_LM,T_K,Cp_model_J_mol_K,Cp_exp_J_mol_K,cpres_J_mol_K")
    foreach(r -> println(io, r), rows)
end
println(now(), "  written: CSV/cp_curves.csv (", length(rows), " rows)")
