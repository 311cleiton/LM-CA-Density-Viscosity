# CHECK ACROSS THE SCAN: the pressure effect that entropy scaling predicts for every density-equivalent parameter set.
#
# In the liquid, the framework makes the Rosenfeld-reduced viscosity a function of s_res alone (ES_theory.jl), so that
#     (d ln eta/dp)_T = (2/3) kappa_T - [(d ln eta/dT)_p + (2/3) alpha_p - 1/(2T)] (dT/dp)_sres,
#     (dT/dp)_sres    = T (V alpha_p - R kappa_T)/(c_p,res + R - R T alpha_p).
# A fit at 0.1 MPa that reproduces the measured temperature derivative of the viscosity therefore predicts the effect of
# pressure from V, alpha_p, kappa_T and c_p,res of the equation of state alone, whatever its alphas. This script
# evaluates that prediction with the measured temperature derivative (VFT fits of CSV/vft_fits.csv, mean of 0.1 and
# 5 MPa) and the EoS at 2.55 MPa (the midpoint, as in ES_theory.jl), at the 18 temperatures and mixtures of our
# viscosity, for:
#   - the seven groups (CSV/parameter_sets.csv): the relation must give the effect of their full entropy-scaling fits
#     (CSV/pressure_terms.csv, CSV/es_params.csv);
#   - every scan fit within the second density tolerance (CSV/scan_eval.csv), with its criteria: density
#     tolerance, eligibility, class of X, kappa_T against Bergua et al.;
#   - the refined sets within the kappa_T tolerance at every point (CSV/promising.csv).
# Per set: the predicted effect 100[eta(5 MPa)/eta(0.1 MPa) - 1] (mean over the temperatures, and at 313.15 K), c_p,res
# at 313.15 K, and the error at 5 MPa if the fit at 0.1 MPa were exact: Phi_eta,5 (sum over the mixtures of the mean of
# [ln(eta_5,calc/eta_5,exp)]²) and the AARD at 5 MPa.
# Writes CSV/scan_pressure_effect.csv; the summary by criterion and by class of X is in the log.
#
# Run from this folder (after ES_theory.jl and tools/import_parameter_sets.jl):
#   julia -t 8 --project=julia_env tools/scan_pressure_effect.jl > logs/scan_pressure_effect.log
include(joinpath(@__DIR__, "..", "es_bin_common.jl"))
using Dates

const HERE = normpath(joinpath(@__DIR__, ".."))
csv(f) = joinpath(HERE, "CSV", f)
println("================ CHECK ACROSS THE SCAN: entropy_scaling (p03-viscosity) ================")
println(now(), "  Clapeyron ", pkgversion(Clapeyron), "; threads: ", Threads.nthreads())
ok_all = true
check(ok, what) = (global ok_all &= ok; println(ok ? "  ok       " : "  PROBLEM  ", what); ok)

runs = load_visc()
const P1, P50 = 1e5, 50e5
const PM, DP = (P1 + P50) / 2, P50 - P1
const T313 = 313.15
const X_CLASSES_NAMES = ["X >= 0.99", "0.9 <= X < 0.99", "0.5 <= X < 0.9", "0.1 <= X < 0.5", "X < 0.1"]

# ---- the measured temperature derivative (VFT, mean of the two pressures) and the measured pressure effect
vt = read_table(csv("vft_fits.csv"))
VFT = Dict((column(vt, "mixture"; T = String)[i], column(vt, "p_Pa")[i]) =>
           [column(vt, "A")[i], column(vt, "B_K")[i], column(vt, "C_K")[i]] for i in eachindex(column(vt, "A")))
dvft(T, c) = -c[2] / (T - c[3])^2
states = NamedTuple[]
for mx in MIXTURES
    r1, r50 = run_of(runs, mx, 1), run_of(runs, mx, 50)
    r1.T == r50.T || error("$mx: the runs at 0.1 and 5 MPa have different temperatures")
    for (k, T) in enumerate(r1.T)
        ST = (dvft(T, VFT[(mx, P1)]) + dvft(T, VFT[(mx, P50)])) / 2
        push!(states, (mx = mx, x = r1.x, T = T, ST = ST, lnr = log(r50.eta[k] / r1.eta[k])))
    end
end
imix = Dict(mx => findall(s -> s.mx == mx, states) for mx in MIXTURES)
i313 = Dict(mx => only(findall(s -> s.mx == mx && s.T == T313, states)) for mx in MIXTURES)
eff_exp = Dict(mx => mean(100 * expm1(states[i].lnr) for i in imix[mx]) for mx in MIXTURES)
check(length(states) == 18 && all(s -> s.ST < 0, states),
      @sprintf("18 states; measured effect %.2f %% (1:1) and %.2f %% (1:2), mean over the temperatures", eff_exp["1:1"], eff_exp["1:2"]))

# ---- the relation for one model
function predict(m)
    lnr = fill(NaN, length(states))
    cp = fill(NaN, length(states))
    for (i, s) in enumerate(states)
        L = try
            liquid_props(m, PM, s.T, s.x)
        catch
            nothing
        end
        L === nothing && continue
        dTdp = s.T * (L.V * L.alpha - RGAS * L.kappaT) / (L.cpres + RGAS - RGAS * s.T * L.alpha)
        Sp = (2 / 3) * L.kappaT - (s.ST + (2 / 3) * L.alpha - 1 / (2 * s.T)) * dTdp
        lnr[i], cp[i] = Sp * DP, L.cpres
    end
    eff = 100 .* expm1.(lnr)
    ok = all(isfinite, lnr)
    return (ok = ok, lnr = lnr, cp = cp,
            eff_mean = Dict(mx => mean(eff[imix[mx]]) for mx in MIXTURES),
            eff_313 = Dict(mx => eff[i313[mx]] for mx in MIXTURES),
            cp_313 = Dict(mx => cp[i313[mx]] for mx in MIXTURES),
            Phi_eta_5 = sum(mean((lnr[i] - states[i].lnr)^2 for i in imix[mx]) for mx in MIXTURES),
            AARD_5 = 100 * mean(abs(expm1(lnr[i] - states[i].lnr)) for i in eachindex(states)))
end
# X of all sites in LM:CA 1:1 at 298.15 K and 0.1 MPa (as eval_point of the saft folder)
function xall(m)
    V = vliq(m, 1e5, 298.15, [0.5, 0.5])
    isfinite(V) || return NaN
    Xs = CL.X(m, V, 298.15, [0.5, 0.5])
    return 0.5 * mean(Xs[1]) + 0.5 * mean(Xs[2])
end

# ---- the seven groups against their full entropy-scaling fits
println("\nThe seven groups: the relation (exact fit at 0.1 MPa) against the full entropy-scaling fit")
tmpl = template(false)
pt = read_table(csv("pressure_terms.csv"))
ptc, ptm, ptT = column(pt, "candidate"; T = String), column(pt, "mixture"; T = String), column(pt, "T_K")
pte, ptcp = column(pt, "effect_model_pct"), column(pt, "cp_res_J_mol_K")
ep = read_table(csv("es_params.csv"))
epc, epv = column(ep, "candidate"; T = String), column(ep, "variant"; T = String)
grp = Dict{String,Any}()
for n in GROUPS
    r = predict(load_candidate(n))
    grp[n] = r
    d_eff, d_cp = 0.0, 0.0
    for (i, s) in enumerate(states)
        k = only(findall(j -> ptc[j] == n && ptm[j] == s.mx && ptT[j] == s.T, eachindex(ptc)))
        d_eff = max(d_eff, abs(100 * expm1(r.lnr[i]) - pte[k]))
        d_cp = max(d_cp, abs(r.cp[i] / ptcp[k] - 1))
    end
    kf = only(findall(j -> epc[j] == n && epv[j] == "full", eachindex(epc)))
    aard_full = column(ep, "AARD_50bar_pct")[kf]
    @printf("  %-3s effect %.2f / %.2f %% (mean, 1:1 / 1:2); c_p,res at 313.15 K %.1f / %.1f J/mol/K; AARD at 5 MPa %.2f %% (full fit %.2f %%)\n",
            n, r.eff_mean["1:1"], r.eff_mean["1:2"], r.cp_313["1:1"], r.cp_313["1:2"], r.AARD_5, aard_full)
    check(d_cp < 1e-8, @sprintf("%-3s c_p,res at 2.55 MPa equals that of pressure_terms.csv (largest relative difference %.1e)", n, d_cp))
    # the relation uses the measured temperature derivative, the full fit its own; they differ by the slope of the
    # deviations of the fit at 0.1 MPa
    check(d_eff < 0.5, @sprintf("%-3s the relation gives the effect of the full fit within 0.5 percentage points (largest difference %.3f)", n, d_eff))
    check(abs(r.AARD_5 - aard_full) < 0.25, @sprintf("%-3s the relation gives the AARD at 5 MPa of the full fit within 0.25 percentage points (%.3f)", n, abs(r.AARD_5 - aard_full)))
end

# ---- the scan and the promising sets
se = read_table(csv("scan_eval.csv"))
scol(n; T = Float64) = column(se, n; T = T)
Zs = hcat([scol(n) for n in ZNAMES]...)
ns = size(Zs, 1)
pr = read_table(csv("promising.csv"))
Zp = hcat([column(pr, n) for n in ZNAMES]...)
np = size(Zp, 1)
println("\nScan: $ns fits within the second tolerance; promising sets: $np")
flush(stdout)
res_s = Vector{Any}(undef, ns)
res_p = Vector{Any}(undef, np)
t0 = time()
Threads.@threads :dynamic for k in 1:(ns + np)
    if k <= ns
        res_s[k] = predict(model_at(tmpl, Zs[k, :]))
    else
        m = model_at(tmpl, Zp[k - ns, :])
        res_p[k - ns] = merge(predict(m), (X = xall(m),))
    end
end
@printf("evaluated in %.1f min\n", (time() - t0) / 60)
nfail = count(r -> !r.ok, res_s) + count(r -> !r.ok, res_p)
check(nfail == 0, "every set has a liquid root and finite properties at the 18 states ($nfail failures)")

# ---- the table
rdmax = max.(abs.(scol("RDkT_min_1_1")), abs.(scol("RDkT_max_1_1")), abs.(scol("RDkT_min_1_2")), abs.(scol("RDkT_max_1_2")))
mmean = (Zs[:, 1] .+ Zs[:, 7]) ./ 2
gt = read_table(csv("parameter_sets.csv"))
gcol(n, g; T = Float64) = column(gt, n; T = T)[findfirst(==(g), column(gt, "group"; T = String))]
cols = ["source", "id", "S_over_S_ref", "within_S_ref", "eligible_tol2", "eligible", "X_class", "X_all", "S_kappa",
        "RDkT_mean_1_1", "RDkT_mean_1_2", "RDkT_maxabs", "m_mean", "cp_res_313_1_1", "cp_res_313_1_2",
        "effect_mean_1_1_pct", "effect_mean_1_2_pct", "effect_313_1_1_pct", "effect_313_1_2_pct", "ratio_1_1",
        "ratio_1_2", "Phi_eta_5", "AARD_5MPa_pct"]
rows = Dict{String,Any}[]
function addrow(src, id, r, extra)
    d = Dict{String,Any}("source" => src, "id" => id, "cp_res_313_1_1" => r.cp_313["1:1"], "cp_res_313_1_2" => r.cp_313["1:2"],
        "effect_mean_1_1_pct" => r.eff_mean["1:1"], "effect_mean_1_2_pct" => r.eff_mean["1:2"],
        "effect_313_1_1_pct" => r.eff_313["1:1"], "effect_313_1_2_pct" => r.eff_313["1:2"],
        "ratio_1_1" => r.eff_mean["1:1"] / eff_exp["1:1"], "ratio_1_2" => r.eff_mean["1:2"] / eff_exp["1:2"],
        "Phi_eta_5" => r.Phi_eta_5, "AARD_5MPa_pct" => r.AARD_5)
    push!(rows, merge(d, extra))
end
for n in GROUPS
    z = group_info(n).z
    addrow("group", n, grp[n], Dict{String,Any}("S_over_S_ref" => gcol("S_over_S_ref", n),
        "within_S_ref" => gcol("within_S_ref", n; T = String) == "true", "eligible_tol2" => gcol("eligible", n; T = String) == "true",
        "eligible" => gcol("eligible", n; T = String) == "true" && gcol("within_S_ref", n; T = String) == "true",
        "X_class" => Int(gcol("X_class", n)), "X_all" => gcol("X_all", n), "S_kappa" => gcol("S_kappa", n),
        "RDkT_mean_1_1" => gcol("RDkT_mean_1_1", n), "RDkT_mean_1_2" => gcol("RDkT_mean_1_2", n),
        "RDkT_maxabs" => gcol("RDkT_maxabs", n), "m_mean" => (z[1] + z[7]) / 2))
end
for k in 1:ns
    addrow("scan", string(Int(scol("start")[k])), res_s[k], Dict{String,Any}("S_over_S_ref" => scol("S_over_S_ref")[k],
        "within_S_ref" => scol("eq_S_ref"; T = String)[k] == "true", "eligible_tol2" => scol("eligible_tol2"; T = String)[k] == "true",
        "eligible" => scol("eligible"; T = String)[k] == "true", "X_class" => Int(scol("X_class")[k]), "X_all" => scol("X_all")[k],
        "S_kappa" => scol("S_kappa")[k], "RDkT_mean_1_1" => scol("RDkT_mean_1_1")[k], "RDkT_mean_1_2" => scol("RDkT_mean_1_2")[k],
        "RDkT_maxabs" => rdmax[k], "m_mean" => mmean[k]))
end
for k in 1:np
    addrow("promising", column(pr, "source"; T = String)[k] * " job " * column(pr, "job"; T = String)[k] * " w " * column(pr, "w"; T = String)[k],
        res_p[k], Dict{String,Any}("eligible_tol2" => column(pr, "eligible_tol2"; T = String)[k] == "true",
        "eligible" => column(pr, "eligible"; T = String)[k] == "true", "X_class" => Int(column(pr, "X_class")[k]),
        "X_all" => res_p[k].X, "S_kappa" => column(pr, "S_kappa")[k], "m_mean" => (Zp[k, 1] + Zp[k, 7]) / 2))
end
write_rows(csv("scan_pressure_effect.csv"), rows, cols;
    comments = ["Pressure effect predicted by entropy scaling when its fit at 0.1 MPa reproduces the measured temperature derivative, by tools/scan_pressure_effect.jl",
                "effect: 100 [eta(5 MPa)/eta(0.1 MPa) - 1], from (d ln eta/dp)_T = (2/3) kappa_T - [(d ln eta/dT)_p + (2/3) alpha_p - 1/(2T)] (dT/dp)_sres with the EoS at 2.55 MPa and the VFT slope of the data",
                @sprintf("measured effect (mean over 9 temperatures): 1:1 %.4f %%, 1:2 %.4f %%; ratio = predicted/measured mean effect", eff_exp["1:1"], eff_exp["1:2"]),
                "Phi_eta_5: sum over the mixtures of the mean of [ln(eta_5,calc/eta_5,exp)]² with an exact fit at 0.1 MPa; AARD_5MPa: the same as AARD over the 18 points",
                "source: group (the seven groups), scan (saft/CSV/scan_eval.csv, within the second density tolerance), promising (saft/CSV/promising.csv); X_class 1-5 = A-E, 0 = group 0",
                "RDkT_*: deviation of kappa_T from Bergua et al. (2022) in %; m_mean: mean of the segment numbers of LM and CA; cp_res at 313.15 K and 2.55 MPa"])

# ---- summaries
pct(v, q) = isempty(v) ? NaN : quantile(v, q)
function summarize(label, idx)
    e = [rows[i]["effect_mean_1_1_pct"] for i in idx]
    f = [rows[i]["effect_mean_1_2_pct"] for i in idx]
    a = [rows[i]["AARD_5MPa_pct"] for i in idx]
    near = count(i -> abs(rows[i]["effect_mean_1_1_pct"] - eff_exp["1:1"]) <= 1 && abs(rows[i]["effect_mean_1_2_pct"] - eff_exp["1:2"]) <= 1, idx)
    @printf("  %-52s %5d | 1:1 %5.2f (%5.2f-%5.2f) | 1:2 %5.2f (%5.2f-%5.2f) | AARD 5 MPa %5.2f (%5.2f-%5.2f) | within 1 pp: %d\n",
            label, length(idx), pct(e, 0.5), pct(e, 0.1), pct(e, 0.9), pct(f, 0.5), pct(f, 0.1), pct(f, 0.9),
            pct(a, 0.5), pct(a, 0.1), pct(a, 0.9), near)
end
S = findall(r -> r["source"] == "scan", rows)
P = findall(r -> r["source"] == "promising", rows)
@printf("\nPredicted effect (mean over the temperatures; median, 10-90 %% range) and AARD at 5 MPa; measured effect %.2f %% (1:1), %.2f %% (1:2)\n",
        eff_exp["1:1"], eff_exp["1:2"])
summarize("scan fits within the second density tolerance", S)
summarize("  within Phi_rho,ref", filter(i -> rows[i]["within_S_ref"], S))
summarize("  eligible, within the second tolerance", filter(i -> rows[i]["eligible_tol2"], S))
summarize("  eligible, within Phi_rho,ref", filter(i -> rows[i]["eligible"], S))
summarize("  not eligible", filter(i -> !rows[i]["eligible_tol2"], S))
for lim in (50, 20, 5)
    summarize(@sprintf("  eligible, |mean RD of kappa_T| <= %d %% (both mixtures)", lim),
            filter(i -> rows[i]["eligible_tol2"] && abs(rows[i]["RDkT_mean_1_1"]) <= lim && abs(rows[i]["RDkT_mean_1_2"]) <= lim, S))
end
summarize("  eligible, kappa_T within 1 % at every point", filter(i -> rows[i]["eligible_tol2"] && rows[i]["RDkT_maxabs"] <= 1, S))
summarize("promising sets (kappa_T within its tolerance at every point)", P)
println("\nBy class of X (eligible scan fits within the second tolerance), with c_p,res at 313.15 K (1:1):")
for c in 1:5
    idx = filter(i -> rows[i]["eligible_tol2"] && rows[i]["X_class"] == c, S)
    isempty(idx) && continue
    cp = [rows[i]["cp_res_313_1_1"] for i in idx]
    summarize(@sprintf("  class %s (%s), c_p,res %.0f (%.0f-%.0f)", "ABCDE"[c], X_CLASSES_NAMES[c], pct(cp, 0.5), pct(cp, 0.1), pct(cp, 0.9)), idx)
end
E = filter(i -> rows[i]["eligible_tol2"], S)
v(n) = [rows[i][n] for i in E]
effm = (v("effect_mean_1_1_pct") .+ v("effect_mean_1_2_pct")) ./ 2
kt = (abs.(v("RDkT_mean_1_1")) .+ abs.(v("RDkT_mean_1_2"))) ./ 2
cpm = (v("cp_res_313_1_1") .+ v("cp_res_313_1_2")) ./ 2
println("\nCorrelation over the eligible scan fits (Pearson r) of the predicted effect (mean of both mixtures) with:")
@printf("  c_p,res at 313.15 K: %+.3f | |mean RD of kappa_T|: %+.3f | X of all sites: %+.3f | mean segment number: %+.3f\n",
        cor(effm, cpm), cor(effm, kt), cor(effm, v("X_all")), cor(effm, v("m_mean")))
@printf("  and of c_p,res with: X of all sites %+.3f | mean segment number %+.3f | |mean RD of kappa_T| %+.3f\n",
        cor(cpm, v("X_all")), cor(cpm, v("m_mean")), cor(cpm, kt))
emin = argmin(effm)
@printf("  smallest predicted effect among them: %.2f %% (1:1) / %.2f %% (1:2), start %s, c_p,res %.0f J/mol/K, class %s\n",
        rows[E[emin]]["effect_mean_1_1_pct"], rows[E[emin]]["effect_mean_1_2_pct"], rows[E[emin]]["id"], cpm[emin], "ABCDE"[rows[E[emin]]["X_class"]])
println("\nAll checks passed: ", ok_all)
