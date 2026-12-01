# WHICH ENTROPY HEATING AND COMPRESSION CHANGE: task 2.3 of reports/2026-11-30-TODO-manuscript-v03-LM-CA.md (group 17).
#
# The residual entropy of SAFT-VR Mie is the sum of the entropies of its four terms (hard sphere, dispersion, chain,
# association): with a_t = A_t/(nRT) of term t at the molar volume V and the temperature T,
#     S_t = -R (a_t + T da_t/dT),
# and its derivatives at constant pressure and temperature follow from those at constant volume:
#     (dS_t/dT)_p = (dS_t/dT)_V + (dS_t/dV)_T V alpha_p,      (dS_t/dp)_T = -(dS_t/dV)_T V kappa_T.
# Entropy scaling predicts the effect of pressure through the ratio of the two total derivatives, (dT/dp)_sres =
# -(ds_res/dp)_T/(ds_res/dT)_p (Eq. 17). This script splits both derivatives into the four terms for the parameter sets of
# CSV/parameter_sets.csv (B, D, E, A2 and 0) at the 18 states of our viscosity (2.55 MPa, as ES_theory.jl), to show which
# entropy heating changes and which compression changes.
#
# Checks: the sum of the S_t equals s_res of the full model; the sums of the derivatives equal Eq. (S8),
# (ds_res/dT)_p = (c_p,res + R)/T - R alpha_p and (ds_res/dp)_T = R kappa_T - V alpha_p.
# The derivatives come from ForwardDiff, the association with the implicit-function derivatives (load_candidate_iad).
#
# Run from this folder:
#   julia --project=julia_env tools/entropy_terms.jl > logs/entropy_terms.log
# Writes CSV/entropy_terms.csv.
include(joinpath(@__DIR__, "..", "es_bin_common.jl"))
using Dates

const HERE = normpath(joinpath(@__DIR__, ".."))
csv(f) = joinpath(HERE, "CSV", f)
const TERMS = ("hs", "disp", "chain", "assoc")
const PM = (1e5 + 50e5) / 2
const SETS_T = ["B", "D", "E", "A2", "0"]
println("================ ENTROPY OF THE TERMS: entropy_scaling (p03-viscosity) ================")
println(now(), "  Clapeyron ", pkgversion(Clapeyron))
ok_all = true
check(ok, what) = (global ok_all &= ok; println(ok ? "  ok       " : "  PROBLEM  ", what); ok)

function aterm(m, t, V, T, x)
    t == "hs" && return CL.a_hs(m, V, T, x)
    t == "disp" && return CL.a_disp(m, V, T, x)
    t == "chain" && return CL.a_chain(m, V, T, x)
    return CL.a_assoc(m, V, T, x)
end
# S_t and its derivatives at constant V and constant T [J/(mol K), per K, per m³/mol]
function sterm(m, t, V, T, x)
    f(y) = aterm(m, t, y[1], y[2], x)
    y = [V, T]
    a = f(y)
    g = ForwardDiff.gradient(f, y)
    H = ForwardDiff.hessian(f, y)
    return (S = -RGAS * (a + T * g[2]), dSdT_V = -RGAS * (2 * g[2] + T * H[2, 2]), dSdV_T = -RGAS * (g[1] + T * H[1, 2]))
end

runs = load_visc()
states = [(mx = mx, x = run_of(runs, mx, 1).x, T = T) for mx in MIXTURES for T in run_of(runs, mx, 1).T]
check(length(states) == 18, "18 states (2 mixtures, 9 temperatures)")
cols = ["set", "mixture", "T_K", "V_m3_mol", "alpha_p_1_K", "kappa_T_1_Pa", "cp_res_J_mol_K", "s_res_J_mol_K", "X_all",
        ["S_$t" for t in TERMS]..., ["dSdT_p_$t" for t in TERMS]..., ["dSdp_T_$t" for t in TERMS]...,
        "dsdT_p", "dsdp_T", "share_assoc_dT", "share_assoc_dp", "dTdp_sres_K_MPa"]
rows = Dict{String,Any}[]
worst = (S = 0.0, dT = 0.0, dp = 0.0)
for n in SETS_T
    m = load_candidate_iad(n)
    for s in states
        L = liquid_props(m, PM, s.T, s.x)
        V, al, kT = L.V, L.alpha, L.kappaT
        tv = Dict(t => sterm(m, t, V, s.T, s.x) for t in TERMS)
        dT = Dict(t => tv[t].dSdT_V + tv[t].dSdV_T * V * al for t in TERMS)
        dp = Dict(t => -tv[t].dSdV_T * V * kT for t in TERMS)        # per Pa
        Ssum = sum(tv[t].S for t in TERMS)
        dTsum, dpsum = sum(values(dT)), sum(values(dp))
        dT_S8 = (L.cpres + RGAS) / s.T - RGAS * al
        dp_S8 = RGAS * kT - V * al
        global worst = (S = max(worst.S, abs(Ssum / L.s - 1)), dT = max(worst.dT, abs(dTsum / dT_S8 - 1)), dp = max(worst.dp, abs(dpsum / dp_S8 - 1)))
        d = Dict{String,Any}("set" => n, "mixture" => s.mx, "T_K" => s.T, "V_m3_mol" => V, "alpha_p_1_K" => al, "kappa_T_1_Pa" => kT,
                             "cp_res_J_mol_K" => L.cpres, "s_res_J_mol_K" => L.s, "X_all" => L.Xall, "dsdT_p" => dTsum,
                             "dsdp_T" => dpsum * 1e6, "share_assoc_dT" => dT["assoc"] / dTsum, "share_assoc_dp" => dp["assoc"] / dpsum,
                             "dTdp_sres_K_MPa" => -dpsum / dTsum * 1e6)
        for t in TERMS
            d["S_$t"] = tv[t].S
            d["dSdT_p_$t"] = dT[t]
            d["dSdp_T_$t"] = dp[t] * 1e6                              # per MPa
        end
        push!(rows, d)
    end
end
check(worst.S < 1e-8, @sprintf("the S_t add up to s_res of the full model (largest relative difference %.1e)", worst.S))
check(worst.dT < 1e-8, @sprintf("the (dS_t/dT)_p add up to (c_p,res + R)/T - R alpha_p, Eq. (S8) (largest relative difference %.1e)", worst.dT))
check(worst.dp < 1e-8, @sprintf("the (dS_t/dp)_T add up to R kappa_T - V alpha_p, Eq. (S8) (largest relative difference %.1e)", worst.dp))
# the slope of the isomorphs against pressure_terms.csv (the same sets and states)
pt = read_table(csv("pressure_terms.csv"))
ptc, ptm, ptT, ptd = column(pt, "candidate"; T = String), column(pt, "mixture"; T = String), column(pt, "T_K"), column(pt, "dTdp_sres_K_MPa")
dmax = maximum(abs(r["dTdp_sres_K_MPa"] / ptd[only(findall(j -> ptc[j] == r["set"] && ptm[j] == r["mixture"] && ptT[j] == r["T_K"], eachindex(ptc)))] - 1) for r in rows)
check(dmax < 1e-6, @sprintf("(dT/dp)_sres equals that of CSV/pressure_terms.csv (largest relative difference %.1e)", dmax))
write_rows(csv("entropy_terms.csv"), rows, cols;
    comments = ["Entropy of the four terms of SAFT-VR Mie and its derivatives at 2.55 MPa, by tools/entropy_terms.jl",
                "S_t = -R (a_t + T da_t/dT) [J/(mol K)]; dSdT_p_t = (dS_t/dT)_p [J/(mol K2)]; dSdp_T_t = (dS_t/dp)_T [J/(mol K MPa)]; dsdT_p, dsdp_T: their sums",
                "share_assoc_dT, share_assoc_dp: the association term's share of (ds_res/dT)_p and of (ds_res/dp)_T"])

println("\nShare of each term in the change of s_res on heating, (ds_res/dT)_p, and on compression, (ds_res/dp)_T, at 313.15 K (%):")
for n in SETS_T, mx in MIXTURES
    r = only(filter(r -> r["set"] == n && r["mixture"] == mx && r["T_K"] == 313.15, rows))
    @printf("  %-3s %s  heating: %s | compression: %s | (dT/dp)_sres %.3f K/MPa\n", n, mx,
            join([@sprintf("%s %+5.0f", t, 100 * r["dSdT_p_$t"] / r["dsdT_p"]) for t in TERMS], ", "),
            join([@sprintf("%s %+5.0f", t, 100 * r["dSdp_T_$t"] / r["dsdp_T"]) for t in TERMS], ", "), r["dTdp_sres_K_MPa"])
end
println("\nAll checks passed: ", ok_all)
