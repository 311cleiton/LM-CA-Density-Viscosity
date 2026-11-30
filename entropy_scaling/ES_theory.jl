# Group 3 of reports/2026-11-13-TODO-EntropyScaling-binary-LM-CA.md: the predicted effect of pressure of
# the candidates, compared with the data.
#
# Theory. In the liquid (where the sigmoid W of the framework vanishes), the framework of
# EntropyScaling 0.4.1 makes the Rosenfeld-reduced viscosity eta~ = eta/(rho_N^(2/3) sqrt(M k T/N_A)) a function of the
# residual entropy alone at a fixed composition: eta~ = eta^s(s^s) Y0+min (-s_res/R)^(-2/3). Therefore
#     (d ln eta~/dp)_T = -(d ln eta~/dT)_p (dT/dp)_sres,
#     (d ln eta~/dp)_T = (d ln eta/dp)_T - (2/3) kappa_T,   (d ln eta~/dT)_p = (d ln eta/dT)_p + (2/3) alpha_p - 1/(2T),
#     (dT/dp)_sres = -(ds_res/dp)_T/(ds_res/dT)_p = T (V alpha_p - R kappa_T)/(c_p,res + R - R T alpha_p),
# whatever the alphas. For a given (d ln eta/dT)_p, the predicted pressure effect depends on the
# slope of the isentropes of s_res (the isomorphs) in the (p, T) plane, that is on V alpha_p,
# kappa_T and c_p,res of the EoS. The slope of the isochrones of eta~ of the data, (dT/dp)_eta~, gives the c_p,res that
# entropy scaling would need, and the density-scaling exponents gamma = (d ln T/d ln rho) along s_res = const (EoS) and
# along eta~ = const (data) restate the same comparison.
#
# Steps:
#   1. Data: VFT fit ln eta = A + B/(T - C) of each mixture and pressure, for (d ln eta/dT)_p; the measured pressure
#      coefficient is the secant ln(eta_50/eta_1)/(49 bar) at each temperature. Midpoint rule: the temperature
#      derivative is the mean of those at 1 and 50 bar, and the EoS is evaluated at 25.5 bar.
#   2. Calorimetric check: C_p,m of Bergua et al. (2022) minus the Joback ideal-gas C_p (CSV/bergua2022_LM_CA.csv).
#   3. For each candidate (full fit of CSV/es_params.csv): the model's own derivatives; checks of the equation (local,
#      by differences of the model's viscosity) and of (dT/dp)_sres (by differences of s_res); the c_p,res required by
#      the data; the exponents gamma; and the pressure effect that entropy scaling predicts with the calorimetric c_p,res.
#   4. The terms of c_v,res (hard sphere, dispersion, chain, association) at 1 bar: c_p,res = c_v,res + T V alpha_p²/kappa_T - R.
#   5. Composition: s^s and ln eta of the two mixtures at each temperature.
# Writes CSV/pressure_terms.csv, CSV/cv_terms.csv, CSV/cp_res_check.csv, CSV/composition_slopes.csv and CSV/vft_fits.csv.
# Run from this folder:
#   julia --project=julia_env ES_theory.jl > logs/es_theory.log
include(joinpath(@__DIR__, "es_bin_common.jl"))
using Dates

println("================ ES_theory.jl: ", Dates.format(now(), "yyyy-mm-ddTHH:MM:SS"), " ================")
runs = load_visc()
ok = Bool[]
check(name, cond) = (push!(ok, cond); @printf("  %-104s %s\n", name, cond ? "ok" : "FAILED"))
const P1, P50 = 1e5, 50e5
const PM = (P1 + P50) / 2
const DP = P50 - P1

# ---------------------------------------------------------------------------------------------------------------------
println("\n1. Data: VFT fits and the measured pressure coefficient")
vft(T, c) = c[1] + c[2] / (T - c[3])                       # ln(eta / mPa s)
dvft(T, c) = -c[2] / (T - c[3])^2
VFT = Dict{Tuple{String,Float64},Vector{Float64}}()
vft_rows = Dict{String,Any}[]
for r in runs
    y = log.(1e3 .* r.eta)
    sol = LsqFit.curve_fit((T, c) -> vft.(T, Ref(c)), r.T, y, [-3.0, 800.0, 170.0]; autodiff = :forwarddiff, maxIter = 10_000)
    c = LsqFit.coef(sol)
    VFT[(r.label, r.p)] = c
    dev = 100 .* (exp.(vft.(r.T, Ref(c)) .- y) .- 1)
    # derivative check: central differences of the data at the interior points
    cd = [(y[k+1] - y[k-1]) / (r.T[k+1] - r.T[k-1]) for k in 2:length(r.T)-1]
    dd = maximum(abs.(cd ./ dvft.(r.T[2:end-1], Ref(c)) .- 1))
    @printf("  %-16s A %.5f, B %.3f K, C %.3f K; AARD %.3f %% (max %.3f %%); d ln eta/dT %.5f to %.5f 1/K; central differences within %.2f %%\n",
            r.name, c..., mean(abs.(dev)), maximum(abs.(dev)), dvft(r.T[1], c), dvft(r.T[end], c), 100 * dd)
    check(@sprintf("%-16s VFT represents the data within 0.5 %% and its slope the central differences within 3 %%", r.name),
          maximum(abs.(dev)) < 0.5 && dd < 0.03)
    push!(vft_rows, Dict{String,Any}("run" => r.name, "mixture" => r.label, "p_Pa" => r.p, "A" => c[1], "B_K" => c[2], "C_K" => c[3],
                                     "AARD_pct" => mean(abs.(dev)), "MAXD_pct" => maximum(abs.(dev)), "slope_vs_central_diff_max_rel" => dd))
end
write_rows(joinpath(@__DIR__, "CSV", "vft_fits.csv"), vft_rows,
           ["run", "mixture", "p_Pa", "A", "B_K", "C_K", "AARD_pct", "MAXD_pct", "slope_vs_central_diff_max_rel"];
           comments = ["VFT fit ln(eta/mPa s) = A + B/(T - C) of each run, by ES_theory.jl; used only for the temperature derivative of the data"])

# ---------------------------------------------------------------------------------------------------------------------
println("\n2. Calorimetric residual heat capacity: Bergua et al. (2022) C_p,m minus the Joback ideal-gas C_p")
jb = joback_ideal()
B = read_table(joinpath(@__DIR__, "CSV", "bergua2022_LM_CA.csv"))
blab, bT, bCp, bUCp = column(B, "LMCA"; T = String), column(B, "T_K"), column(B, "Cp_J_mol_K"), column(B, "U_Cp_J_mol_K")
models = Dict(n => load_candidate(n) for n in CANDIDATES)
cal_rows = Dict{String,Any}[]
for k in eachindex(bT)
    mx = blab[k]
    x = mx == "1:1" ? [0.5, 0.5] : [1 / 3, 2 / 3]
    cLM = isobaric_heat_capacity(jb, 0.1e6, bT[k], [1.0, 0.0])
    cCA = isobaric_heat_capacity(jb, 0.1e6, bT[k], [0.0, 1.0])
    cig = x[1] * cLM + x[2] * cCA
    row = Dict{String,Any}("mixture" => mx, "T_K" => bT[k], "Cp_m_J_mol_K" => bCp[k], "U_Cp_J_mol_K" => bUCp[k],
                           "cp_ig_LM_J_mol_K" => cLM, "cp_ig_CA_J_mol_K" => cCA, "cp_ig_mix_J_mol_K" => cig,
                           "cp_res_cal_J_mol_K" => bCp[k] - cig)
    for n in CANDIDATES
        row["cp_res_$(n)_J_mol_K"] = liquid_props(models[n], 0.1e6, bT[k], x).cpres
    end
    push!(cal_rows, row)
end
for mx in ("1:1", "1:2"), T in (298.15, 313.15, 333.15)
    r = only(filter(r -> r["mixture"] == mx && r["T_K"] == T, cal_rows))
    @printf("  %-4s %.2f K: C_p,m %.0f ± %.1f, C_p,ig (Joback) %.1f, c_p,res %.1f J/mol/K | candidates: %s\n", mx, T, r["Cp_m_J_mol_K"],
            r["U_Cp_J_mol_K"], r["cp_ig_mix_J_mol_K"], r["cp_res_cal_J_mol_K"],
            join([@sprintf("%s %.1f", n, r["cp_res_$(n)_J_mol_K"]) for n in CANDIDATES], ", "))
end
write_rows(joinpath(@__DIR__, "CSV", "cp_res_check.csv"), cal_rows,
           vcat(["mixture", "T_K", "Cp_m_J_mol_K", "U_Cp_J_mol_K", "cp_ig_LM_J_mol_K", "cp_ig_CA_J_mol_K", "cp_ig_mix_J_mol_K",
                 "cp_res_cal_J_mol_K"], ["cp_res_$(n)_J_mol_K" for n in CANDIDATES]);
           comments = ["Calorimetric residual heat capacity, by ES_theory.jl: C_p,m of Bergua et al. (2022, SI Table S10; U: expanded, k = 2) minus the ideal-gas C_p of Joback's group contributions (mole average)",
                       "cp_res_<X>: c_p - c_p,ig of candidate X at the same T and 0.1 MPa"])
# calorimetric c_p,res of a mixture at T: linear in T between the two nearest temperatures of Bergua et al. (extrapolated
# by 2.5 K for 1:2 at 293.15 K)
function cpres_cal(mx, T)
    rr = sort(filter(r -> r["mixture"] == mx, cal_rows); by = r -> abs(r["T_K"] - T))[1:2]
    (T1, c1), (T2, c2) = (rr[1]["T_K"], rr[1]["cp_res_cal_J_mol_K"]), (rr[2]["T_K"], rr[2]["cp_res_cal_J_mol_K"])
    return c1 + (c2 - c1) * (T - T1) / (T2 - T1)
end

# ---------------------------------------------------------------------------------------------------------------------
println("\n3. Pressure effect of each candidate: equation, checks and the c_p,res the data require")
tab = read_table(joinpath(@__DIR__, "CSV", "es_params.csv"))
cand_col, var_col = column(tab, "candidate"; T = String), column(tab, "variant"; T = String)
function full_alphas(n)
    k = only(findall(i -> cand_col[i] == n && var_col[i] == "full", eachindex(cand_col)))
    return [column(tab, nm * sp)[k] for sp in ("_LM", "_CA") for nm in ALPHA_NAMES]
end

# EoS quantities of the isomorph slope at p, T, x
function iso(m, p, T, x)
    L = liquid_props(m, p, T, x)
    dTdp = T * (L.V * L.alpha - RGAS * L.kappaT) / (L.cpres + RGAS - RGAS * T * L.alpha)
    gam = (L.V * L.alpha / L.kappaT - RGAS) / L.cvres
    return merge(L, (dTdp_s = dTdp, gamma_s = gam))
end
# eta~ derivatives from those of eta
lt_T(ST, L, T) = ST + (2 / 3) * L.alpha - 1 / (2T)
lt_p(Sp, L) = Sp - (2 / 3) * L.kappaT
# density-scaling exponent of eta~ from its derivatives: -(d ln eta~/d ln rho)_T / (T (d ln eta~/dT)_rho)
gamma_eta(ST, Sp, L, T) = (gp = lt_p(Sp, L); gT = lt_T(ST, L, T) + gp * L.alpha / L.kappaT; -(gp / L.kappaT) / (T * gT))

pr_rows = Dict{String,Any}[]
for n in CANDIDATES
    m = load_candidate(n)
    zd = load_zero_density(n)
    a = full_alphas(n)
    model = es_model(m, es_param(m, zd; alphas = a))
    lnη(p, T, x) = log(viscosity(model, p, T, x; phase = :liquid))
    worst_loc, worst_iso, worst_sec, worst_gam = 0.0, 0.0, 0.0, 0.0
    for mx in MIXTURES
        r1, r50 = run_of(runs, mx, 1), run_of(runs, mx, 50)
        x = r1.x
        for (k, T) in enumerate(r1.T)
            L = iso(m, PM, T, x)
            # data: temperature derivative (mean of the two isobars), pressure secant
            ST_d = (dvft(T, VFT[(mx, P1)]) + dvft(T, VFT[(mx, P50)])) / 2
            Sp_d = log(r50.eta[k] / r1.eta[k]) / DP
            # model: the same quantities from its viscosity
            h = 0.05
            ST_m = ((lnη(P1, T + h, x) - lnη(P1, T - h, x)) / (2h) + (lnη(P50, T + h, x) - lnη(P50, T - h, x)) / (2h)) / 2
            Sp_m = (lnη(P50, T, x) - lnη(P1, T, x)) / DP
            # check 1: the equation holds locally for the model (derivatives at 25.5 bar by central differences)
            ST_loc = (lnη(PM, T + h, x) - lnη(PM, T - h, x)) / (2h)
            Sp_loc = (lnη(PM + 1e5, T, x) - lnη(PM - 1e5, T, x)) / 2e5
            Sp_eq = (2 / 3) * L.kappaT - lt_T(ST_loc, L, T) * L.dTdp_s
            worst_loc = max(worst_loc, abs(Sp_eq / Sp_loc - 1))
            # check 2: (dT/dp)_sres from differences of s_res(T, V(p, T))
            sr(p, t) = sres(m, vliq(m, p, t, x), t, x)
            dsdp = (sr(PM + 1e5, T) - sr(PM - 1e5, T)) / 2e5
            dsdT = (sr(PM, T + h) - sr(PM, T - h)) / (2h)
            worst_iso = max(worst_iso, abs((-dsdp / dsdT) / L.dTdp_s - 1))
            # check 3: the secant of the model equals the equation at the midpoint (second-order error)
            Sp_eq_sec = (2 / 3) * L.kappaT - lt_T(ST_m, L, T) * L.dTdp_s
            worst_sec = max(worst_sec, abs(Sp_eq_sec / Sp_m - 1))
            # what the data require: the isochrone slope of eta~ and the c_p,res that gives the same isomorph slope
            dTdp_eta_d = -lt_p(Sp_d, L) / lt_T(ST_d, L, T)
            dTdp_eta_m = -lt_p(Sp_m, L) / lt_T(ST_m, L, T)
            cp_req = T * (L.V * L.alpha - RGAS * L.kappaT) / dTdp_eta_d - RGAS + RGAS * T * L.alpha
            g_d, g_m = gamma_eta(ST_d, Sp_d, L, T), gamma_eta(ST_m, Sp_m, L, T)
            worst_gam = max(worst_gam, abs(g_m / L.gamma_s - 1))
            # entropy scaling with the calorimetric c_p,res (and the candidate's V, alpha_p, kappa_T): the isomorph slope,
            # the pressure effect it predicts from the measured temperature derivative, and its exponent gamma
            cc = cpres_cal(mx, T)
            dTdp_cal = T * (L.V * L.alpha - RGAS * L.kappaT) / (cc + RGAS - RGAS * T * L.alpha)
            Sp_cal = (2 / 3) * L.kappaT - lt_T(ST_d, L, T) * dTdp_cal
            gam_cal = (L.V * L.alpha / L.kappaT - RGAS) / (cc - (T * L.V * L.alpha^2 / L.kappaT - RGAS))
            push!(pr_rows, Dict{String,Any}("candidate" => n, "mixture" => mx, "x_LM" => x[1], "T_K" => T, "p_mid_Pa" => PM,
                "V_m3_mol" => L.V, "alpha_p_1_K" => L.alpha, "kappa_T_1_Pa" => L.kappaT, "cp_res_J_mol_K" => L.cpres,
                "cv_res_J_mol_K" => L.cvres, "s_res_J_mol_K" => L.s, "dTdp_sres_K_MPa" => 1e6 * L.dTdp_s,
                "dlneta_dT_data_1_K" => ST_d, "dlneta_dp_data_1_MPa" => 1e6 * Sp_d,
                "dlneta_dT_model_1_K" => ST_m, "dlneta_dp_model_1_MPa" => 1e6 * Sp_m,
                "dTdp_etatilde_data_K_MPa" => 1e6 * dTdp_eta_d, "dTdp_etatilde_model_K_MPa" => 1e6 * dTdp_eta_m,
                "cp_res_required_J_mol_K" => cp_req, "gamma_sres" => L.gamma_s, "gamma_etatilde_data" => g_d,
                "gamma_etatilde_model" => g_m, "effect_data_pct" => 100 * (r50.eta[k] / r1.eta[k] - 1),
                "effect_model_pct" => 100 * expm1(Sp_m * DP),
                "kappa_term_share" => (2 / 3) * L.kappaT / Sp_m,
                "cp_res_cal_J_mol_K" => cc, "dTdp_sres_cal_K_MPa" => 1e6 * dTdp_cal,
                "effect_ES_cal_pct" => 100 * expm1(Sp_cal * DP), "gamma_sres_cal" => gam_cal,
                "XLM" => L.XLM, "XCA" => L.XCA))
        end
    end
    check(@sprintf("%-3s the equation gives the model's local (d ln eta/dp)_T at 25.5 bar (largest relative difference %.1e)", n, worst_loc), worst_loc < 1e-5)
    check(@sprintf("%-3s (dT/dp)_sres equals -(ds_res/dp)_T/(ds_res/dT)_p by differences (largest relative difference %.1e)", n, worst_iso), worst_iso < 1e-5)
    check(@sprintf("%-3s the midpoint equation gives the model's 1-50 bar secant (largest relative difference %.1e)", n, worst_sec), worst_sec < 2e-3)
    check(@sprintf("%-3s gamma of eta~ of the model equals gamma of s_res of the EoS (largest relative difference %.1e)", n, worst_gam), worst_gam < 2e-3)
    rows = filter(r -> r["candidate"] == n, pr_rows)
    for mx in MIXTURES
        rr = filter(r -> r["mixture"] == mx, rows)
        g(c) = [r[c] for r in rr]
        @printf("  %-3s %-6s (dT/dp)_sres %.3f-%.3f K/MPa | (dT/dp)_eta~ data %.3f-%.3f, model %.3f-%.3f K/MPa | c_p,res EoS %.1f-%.1f, required %.0f-%.0f J/mol/K | gamma s_res %.2f-%.2f, eta~ data %.2f-%.2f\n",
                n, mx, extrema(g("dTdp_sres_K_MPa"))..., extrema(g("dTdp_etatilde_data_K_MPa"))..., extrema(g("dTdp_etatilde_model_K_MPa"))...,
                extrema(g("cp_res_J_mol_K"))..., extrema(g("cp_res_required_J_mol_K"))..., extrema(g("gamma_sres"))...,
                extrema(g("gamma_etatilde_data"))...)
        @printf("              pressure effect: model %.2f-%.2f %% (mean %.2f) | data %.2f-%.2f %% (mean %.2f) | with the calorimetric c_p,res %.0f-%.0f J/mol/K: %.2f-%.2f %% (mean %.2f), (dT/dp)_sres %.3f-%.3f K/MPa, gamma %.2f-%.2f\n",
                extrema(g("effect_model_pct"))..., mean(g("effect_model_pct")), extrema(g("effect_data_pct"))..., mean(g("effect_data_pct")),
                extrema(g("cp_res_cal_J_mol_K"))..., extrema(g("effect_ES_cal_pct"))..., mean(g("effect_ES_cal_pct")),
                extrema(g("dTdp_sres_cal_K_MPa"))..., extrema(g("gamma_sres_cal"))...)
    end
end
write_rows(joinpath(@__DIR__, "CSV", "pressure_terms.csv"), pr_rows,
           ["candidate", "mixture", "x_LM", "T_K", "p_mid_Pa", "V_m3_mol", "alpha_p_1_K", "kappa_T_1_Pa", "cp_res_J_mol_K",
            "cv_res_J_mol_K", "s_res_J_mol_K", "XLM", "XCA", "dTdp_sres_K_MPa", "dlneta_dT_data_1_K", "dlneta_dp_data_1_MPa",
            "dlneta_dT_model_1_K", "dlneta_dp_model_1_MPa", "dTdp_etatilde_data_K_MPa", "dTdp_etatilde_model_K_MPa",
            "cp_res_required_J_mol_K", "gamma_sres", "gamma_etatilde_data", "gamma_etatilde_model", "effect_data_pct",
            "effect_model_pct", "kappa_term_share", "cp_res_cal_J_mol_K", "dTdp_sres_cal_K_MPa", "effect_ES_cal_pct",
            "gamma_sres_cal"];
           comments = ["Pressure effect of entropy scaling, by ES_theory.jl. EoS properties at 25.5 bar (midpoint of 1 and 50 bar); temperature derivatives: mean of 1 and 50 bar",
                       "dTdp_sres = T (V alpha_p - R kappa_T)/(c_p,res + R - R T alpha_p): slope of the isomorphs (s_res = const) of the EoS",
                       "dTdp_etatilde = -(d ln eta~/dp)_T/(d ln eta~/dT)_p, eta~ = eta/(rho_N^(2/3) sqrt(M k T/N_A)): slope of the isochrones of the Rosenfeld-reduced viscosity (data: measured; model: the fitted framework)",
                       "cp_res_required: the c_p,res that makes dTdp_sres equal to dTdp_etatilde of the data (with the candidate's V, alpha_p, kappa_T); gamma: (d ln T/d ln rho) along s_res = const and along eta~ = const",
                       "kappa_term_share: (2/3) kappa_T over the model's (d ln eta/dp)_T, the part of the predicted pressure coefficient that comes from the density factor of the scaling",
                       "*_cal: entropy scaling with the calorimetric c_p,res (CSV/cp_res_check.csv) and the candidate's V, alpha_p, kappa_T; effect_ES_cal from the measured temperature derivative"])

# ---------------------------------------------------------------------------------------------------------------------
println("\n4. Terms of c_v,res at 1 bar (implicit-function derivatives of the association)")
aterm(m, t, v, T, x) = t == "hs" ? CL.a_hs(m, v, T, x) : t == "disp" ? CL.a_disp(m, v, T, x) :
                       t == "chain" ? CL.a_chain(m, v, T, x) : CL.a_assoc(m, v, T, x)
const TERMS = ("hs", "disp", "chain", "assoc")
cv_rows = Dict{String,Any}[]
for n in CANDIDATES
    mi = load_candidate_iad(n)
    worst = 0.0
    for mx in MIXTURES
        r1 = run_of(runs, mx, 1)
        x = r1.x
        for T in r1.T
            L = liquid_props(mi, P1, T, x)
            row = Dict{String,Any}("candidate" => n, "mixture" => mx, "T_K" => T, "cp_res_J_mol_K" => L.cpres,
                                   "cv_res_J_mol_K" => L.cvres, "X_LM" => L.XLM, "X_CA" => L.XCA,
                                   "cp_minus_cv_res_J_mol_K" => T * L.V * L.alpha^2 / L.kappaT - RGAS)
            s = 0.0
            for t in TERMS
                f(TT) = aterm(mi, t, L.V, TT, x)
                d1 = ForwardDiff.derivative(f, T)
                d2 = ForwardDiff.derivative(TT -> ForwardDiff.derivative(f, TT), T)
                cv = RGAS * (-2T * d1 - T^2 * d2)
                row["cv_$(t)_J_mol_K"] = cv
                s += cv
            end
            worst = max(worst, abs(s / L.cvres - 1), abs((L.cvres + row["cp_minus_cv_res_J_mol_K"]) / L.cpres - 1))
            push!(cv_rows, row)
        end
    end
    check(@sprintf("%-3s the four terms add up to c_v,res, and c_v,res + T V alpha²/kappa_T - R = c_p,res (largest %.1e)", n, worst), worst < 1e-8)
    for mx in MIXTURES
        r = only(filter(r -> r["candidate"] == n && r["mixture"] == mx && r["T_K"] == 313.15, cv_rows))
        @printf("  %-3s %-6s 313.15 K: c_v,res %.1f = hs %.1f + disp %.1f + chain %.1f + assoc %.1f; c_p - c_v %.1f; c_p,res %.1f J/mol/K; X LM %.3f, CA %.3f\n",
                n, mx, r["cv_res_J_mol_K"], r["cv_hs_J_mol_K"], r["cv_disp_J_mol_K"], r["cv_chain_J_mol_K"], r["cv_assoc_J_mol_K"],
                r["cp_minus_cv_res_J_mol_K"], r["cp_res_J_mol_K"], r["X_LM"], r["X_CA"])
    end
end
write_rows(joinpath(@__DIR__, "CSV", "cv_terms.csv"), cv_rows,
           ["candidate", "mixture", "T_K", "cv_hs_J_mol_K", "cv_disp_J_mol_K", "cv_chain_J_mol_K", "cv_assoc_J_mol_K",
            "cv_res_J_mol_K", "cp_minus_cv_res_J_mol_K", "cp_res_J_mol_K", "X_LM", "X_CA"];
           comments = ["Terms of the residual isochoric heat capacity of the liquid at 1 bar, c_v,t = R(-2T da_t/dT - T² d²a_t/dT²) at the liquid volume, by ES_theory.jl",
                       "cp_minus_cv_res = T V alpha_p²/kappa_T - R, so that c_p,res = c_v,res + cp_minus_cv_res"])

# ---------------------------------------------------------------------------------------------------------------------
println("\n5. Composition: s^s and ln eta of the two mixtures at 1 bar")
comp_rows = Dict{String,Any}[]
for n in CANDIDATES
    m = models[n]
    for T in run_of(runs, "1:1", 1).T
        row = Dict{String,Any}("candidate" => n, "T_K" => T)
        ss = Float64[]; le = Float64[]
        for mx in MIXTURES
            r = run_of(runs, mx, 1)
            k = findfirst(==(T), r.T)
            L = liquid_props(m, P1, T, r.x)
            mm = r.x[1] * m.params.segment.values[1] + r.x[2] * m.params.segment.values[2]
            push!(ss, -L.s / (RGAS * mm)); push!(le, log(r.eta[k]))
            row["s_s_$(mx)"], row["ln_eta_$(mx)"] = ss[end], le[end]
        end
        # composition slope (1:1 to 1:2) and temperature slope of 1:1 (VFT derivative over the s^s derivative)
        row["dlneta_dss_composition"] = (le[1] - le[end]) / (ss[1] - ss[end])
        sx(t) = (L = liquid_props(m, P1, t, [0.5, 0.5]); -L.s / (RGAS * (0.5 * sum(m.params.segment.values))))
        dss = (sx(T + 0.05) - sx(T - 0.05)) / 0.1
        row["dlneta_dss_temperature_1:1"] = dvft(T, VFT[("1:1", P1)]) / dss
        push!(comp_rows, row)
    end
    r = only(filter(r -> r["candidate"] == n && r["T_K"] == 313.15, comp_rows))
    @printf("  %-3s 313.15 K: s^s %s | d ln eta/d s^s across composition %.3g, along temperature (1:1) %.3g\n",
            n, join([@sprintf("%s %.4f", mx, r["s_s_$(mx)"]) for mx in MIXTURES], ", "), r["dlneta_dss_composition"],
            r["dlneta_dss_temperature_1:1"])
end
write_rows(joinpath(@__DIR__, "CSV", "composition_slopes.csv"), comp_rows,
           vcat(["candidate", "T_K"], ["s_s_$(mx)" for mx in MIXTURES], ["ln_eta_$(mx)" for mx in MIXTURES],
                ["dlneta_dss_composition", "dlneta_dss_temperature_1:1"]);
           comments = ["Scaled residual entropy and measured ln(eta/Pa s) of the two mixtures at 1 bar, by ES_theory.jl",
                       "dlneta_dss_composition: (ln eta(1:1) - ln eta(1:2))/(s^s(1:1) - s^s(1:2)) at T; dlneta_dss_temperature_1:1: (d ln eta/dT)_p/(ds^s/dT)_p of 1:1 (VFT slope)"])

println("\nAll checks passed: ", all(ok), " (", count(ok), " of ", length(ok), ")")
