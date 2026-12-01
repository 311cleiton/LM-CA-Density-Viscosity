# THE PRESSURE EFFECT OF THE SETS OF TASKS 2.1 AND 2.2 (reports/2026-11-30-TODO-manuscript-v03-LM-CA.md, group 17).
#
# Imports, byte for byte with their SHA-256 checksums (CSV/import_provenance_v03.csv), the sets that the saft folder
# found with chemically typical association (../saft/CSV/typical_sets.csv, tools/typical_assoc.jl) and with the
# geometric mean of the association energies in the cross-association (../saft/CSV/cross_rule_sets.csv,
# tools/cross_rule.jl; optional), and computes for each the effect of pressure that entropy scaling predicts when its
# fit at 0.1 MPa reproduces the measured temperature derivative (the relation of tools/scan_pressure_effect.jl, EoS at
# 2.55 MPa), with c_p,res and (dT/dp)_sres at 313.15 K. The sets of the geometric rule are built with that rule.
#
# Run from this folder:
#   julia --project=julia_env tools/extra_sets_effect.jl > logs/extra_sets_effect.log
# Writes CSV/extra_sets_effect.csv.
include(joinpath(@__DIR__, "..", "es_bin_common.jl"))
using SHA, Dates

const HERE = normpath(joinpath(@__DIR__, ".."))
const SAFT = normpath(joinpath(HERE, "..", "saft"))
csv(f) = joinpath(HERE, "CSV", f)
println("================ PRESSURE EFFECT OF THE SETS OF TASKS 2.1 AND 2.2: entropy_scaling (p03-viscosity) ================")
println(now(), "  Clapeyron ", pkgversion(Clapeyron))
ok_all = true
check(ok, what) = (global ok_all &= ok; println(ok ? "  ok       " : "  PROBLEM  ", what); ok)

# ---- import
prov = String[]
for (f, note) in (("typical_sets.csv", "sets with chemically typical association (saft/tools/typical_assoc.jl)"),
                  ("cross_rule_sets.csv", "sets with the geometric mean of eps_HB in the cross-association (saft/tools/cross_rule.jl)"))
    src = joinpath(SAFT, "CSV", f)
    isfile(src) || (println("  (not present: ../saft/CSV/$f)"); continue)
    dst = csv(f)
    h1 = bytes2hex(open(sha256, src))
    (isfile(dst) && bytes2hex(open(sha256, dst)) == h1) || cp(src, dst; force = true)
    check(bytes2hex(open(sha256, dst)) == h1, "CSV/$f is a byte-for-byte copy of ../saft/CSV/$f (SHA-256 $(h1[1:16])...)")
    push!(prov, join([f, "saft/CSV/" * f, h1, string(filesize(dst)), note], ","))
end
open(csv("import_provenance_v03.csv"), "w") do io
    println(io, "# Files imported from the saft folder by tools/extra_sets_effect.jl on ", Dates.today(), "; source relative to p03-viscosity")
    println(io, "file,source,sha256,bytes,note")
    foreach(l -> println(io, l), prov)
end

# ---- the geometric rule: a copy of setparams! of es_bin_common.jl with eps_HB,12 = sqrt(eps_HB,1 eps_HB,2)
function setparams_geo!(m, z)
    setparams!(m, z)
    εhb12 = sqrt(z[5] * z[11])
    for k in CROSS_POS[]
        m.params.epsilon_assoc.values.values[k] = εhb12
    end
    return m
end
model_geo(tmpl, z) = setparams_geo!(CL.promote_model(eltype(z), tmpl), z)

# ---- the states and the relation (as tools/scan_pressure_effect.jl)
runs = load_visc()
const P1, P50 = 1e5, 50e5
const PM, DP = (P1 + P50) / 2, P50 - P1
vt = read_table(csv("vft_fits.csv"))
VFT = Dict((column(vt, "mixture"; T = String)[i], column(vt, "p_Pa")[i]) => [column(vt, "A")[i], column(vt, "B_K")[i], column(vt, "C_K")[i]]
           for i in eachindex(column(vt, "A")))
dvft(T, c) = -c[2] / (T - c[3])^2
states = NamedTuple[]
for mx in MIXTURES
    r1, r50 = run_of(runs, mx, 1), run_of(runs, mx, 50)
    for (k, T) in enumerate(r1.T)
        push!(states, (mx = mx, x = r1.x, T = T, ST = (dvft(T, VFT[(mx, P1)]) + dvft(T, VFT[(mx, P50)])) / 2, lnr = log(r50.eta[k] / r1.eta[k])))
    end
end
eff_exp = Dict(mx => mean(100 * expm1(s.lnr) for s in states if s.mx == mx) for mx in MIXTURES)
function predict(m)
    lnr, cp, dtdp = fill(NaN, length(states)), fill(NaN, length(states)), fill(NaN, length(states))
    for (i, s) in enumerate(states)
        L = liquid_props(m, PM, s.T, s.x)
        L === nothing && continue
        d = s.T * (L.V * L.alpha - RGAS * L.kappaT) / (L.cpres + RGAS - RGAS * s.T * L.alpha)
        lnr[i] = ((2 / 3) * L.kappaT - (s.ST + (2 / 3) * L.alpha - 1 / (2 * s.T)) * d) * DP
        cp[i], dtdp[i] = L.cpres, d * 1e6
    end
    pick(mx) = [i for i in eachindex(states) if states[i].mx == mx]
    i313(mx) = only([i for i in pick(mx) if states[i].T == 313.15])
    return (eff = Dict(mx => mean(100 .* expm1.(lnr[pick(mx)])) for mx in MIXTURES), cp313 = Dict(mx => cp[i313(mx)] for mx in MIXTURES),
            dtdp313 = Dict(mx => dtdp[i313(mx)] for mx in MIXTURES), aard5 = 100 * mean(abs(expm1(lnr[i] - states[i].lnr)) for i in eachindex(states)))
end
# check: the relation for group B gives its value of CSV/scan_pressure_effect.csv
spe = read_table(csv("scan_pressure_effect.csv"))
kB = findfirst(i -> column(spe, "source"; T = String)[i] == "group" && column(spe, "id"; T = String)[i] == "B", eachindex(column(spe, "id"; T = String)))
rB = predict(load_candidate("B"))
check(abs(rB.eff["1:1"] - column(spe, "effect_mean_1_1_pct")[kB]) < 1e-8, @sprintf("set B: %.4f %% as in CSV/scan_pressure_effect.csv", rB.eff["1:1"]))

# ---- the sets
rows = Dict{String,Any}[]
for (f, geo) in (("typical_sets.csv", false), ("cross_rule_sets.csv", true))
    isfile(csv(f)) || continue
    tab = read_table(csv(f))
    names = column(tab, f == "typical_sets.csv" ? "name" : "set"; T = String)
    for (k, n) in enumerate(names)
        z = [column(tab, q)[k] for q in ZNAMES]
        m = geo ? model_geo(template(false), z) : model_at(template(false), z)
        r = predict(m)
        push!(rows, Dict{String,Any}("set" => n, "rule" => geo ? "geometric" : "arithmetic", "X_class" => Int(column(tab, "X_class")[k]),
            "X_all" => column(tab, "X_all")[k], "RDkT_maxabs" => column(tab, "RDkT_maxabs")[k],
            "effect_mean_1_1_pct" => r.eff["1:1"], "effect_mean_1_2_pct" => r.eff["1:2"], "cp_res_313_1_1" => r.cp313["1:1"],
            "cp_res_313_1_2" => r.cp313["1:2"], "dTdp_sres_313_1_1" => r.dtdp313["1:1"], "dTdp_sres_313_1_2" => r.dtdp313["1:2"],
            "AARD_5MPa_pct" => r.aard5))
        @printf("  %-10s (%s rule, class %s, kappa_T within %.2f %%): effect %.2f / %.2f %% (measured %.2f / %.2f %%); c_p,res at 313.15 K %.1f / %.1f J/mol/K; AARD at 5 MPa %.2f %%\n",
                n, geo ? "geometric" : "arithmetic", "ABCDE"[Int(column(tab, "X_class")[k])], column(tab, "RDkT_maxabs")[k], r.eff["1:1"], r.eff["1:2"],
                eff_exp["1:1"], eff_exp["1:2"], r.cp313["1:1"], r.cp313["1:2"], r.aard5)
    end
end
write_rows(csv("extra_sets_effect.csv"), rows, ["set", "rule", "X_class", "X_all", "RDkT_maxabs", "effect_mean_1_1_pct", "effect_mean_1_2_pct",
           "cp_res_313_1_1", "cp_res_313_1_2", "dTdp_sres_313_1_1", "dTdp_sres_313_1_2", "AARD_5MPa_pct"];
    comments = ["Pressure effect predicted by entropy scaling (relation of tools/scan_pressure_effect.jl, EoS at 2.55 MPa, measured temperature derivative) for the sets of tasks 2.1 and 2.2, by tools/extra_sets_effect.jl",
                @sprintf("measured mean effect: 1:1 %.4f %%, 1:2 %.4f %%; cp_res and dTdp_sres at 313.15 K and 2.55 MPa", eff_exp["1:1"], eff_exp["1:2"])])
println("\nAll checks passed: ", ok_all)
