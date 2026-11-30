# The inputs of the entropy scaling of this folder (method of reports/2026-11-13-TODO-EntropyScaling-binary-LM-CA.md,
# for the seven groups of TODO.md of p03-viscosity, group 5).
#   1. The groups (0, A, A2, B, C2, D, E), built from CSV/parameter_sets.csv with the template of the saft folder,
#      checked against the table, with Mw, lambda_a, the sites and the cross-association. Clapeyron's :dufal rule gives
#      the arithmetic mean of epsilon_HB and the cube-root mean of K (Dufal et al. 2015, Eq. 49). Group 0 has
#      epsilon_HB = 0, so its cross-association is zero and X = 1.
#   2. The liquid at the 36 points (EoS liquid root at the measured T and p): volume, density, s_res, c_p,res, c_v,res,
#      alpha_p, kappa_T and the nonbonded fractions. c_p,res is checked by central differences of the entropy and with
#      the implicit-function derivatives of the association solver. Stability of the liquid at every point: required
#      for the eligible groups; for a group that is not eligible, the homogeneous liquid is used and its
#      stability is recorded.
#   3. Zero-density reference of the species of the candidates: Tc, pc, sigma_CE, eps_CE and Y0+min by the package's search and by
#      the bounded search, the temperature range where the EoS gives B + T dB/dT > 0, and the fallback for a species
#      without a minimum (decision 5): the Y0+min of the other species of the same candidate.
# Writes CSV/candidates_check.csv, CSV/eos_points.csv, CSV/zero_density.csv and CSV/y0plus_curves.csv.
# Run from this folder:
#   julia --project=julia_env ES_inputs.jl > logs/es_inputs.log
include(joinpath(@__DIR__, "es_bin_common.jl"))
using Dates

println("================ ES_inputs.jl: ", Dates.format(now(), "yyyy-mm-ddTHH:MM:SS"), " ================")
runs = load_visc()
@printf("%d runs, %d points\n", length(runs), sum(length(r.T) for r in runs))
ok = Bool[]
check(name, cond) = (push!(ok, cond); @printf("  %-96s %s\n", name, cond ? "ok" : "FAILED"))

# ---------------------------------------------------------------------------------------------------------------------
println("\n1. Groups built from CSV/parameter_sets.csv (imported from the saft folder), against the table")
tools_log = read(joinpath(@__DIR__, "logs", "import_parameter_sets.log"), String)
check("CSV/parameter_sets.csv is the checked copy of ../saft/CSV/parameter_sets.csv (logs/import_parameter_sets.log)",
      occursin("All checks passed: true", tools_log))
cand_rows = Dict{String,Any}[]
models = Dict{String,Any}()
for n in CANDIDATES
    m = load_candidate(n)
    models[n] = m
    z = group_info(n).z
    for i in 1:2
        sp = species_label(n, i)
        v = species_params(m, i)
        t = [z[6(i-1)+1], z[6(i-1)+2], z[6(i-1)+3], z[6(i-1)+4], z[6(i-1)+5], exp(z[6(i-1)+6])]
        devs = [t[k] == 0 ? abs(v[k]) : abs(v[k] / t[k] - 1) for k in 1:6]
        row = Dict{String,Any}("candidate" => n, "species" => sp, "Mw_g_mol" => m.params.Mw.values[i],
                               "lambda_a" => m.params.lambda_a.values[i, i], "max_rel_dev" => maximum(devs))
        for k in 1:6
            row[PARAM_NAMES[k]] = v[k]
            row[PARAM_NAMES[k] * "_table"] = t[k]
        end
        push!(cand_rows, row)
        check(@sprintf("%-6s has the parameters of the table (largest relative deviation %.1e: %s)", sp, maximum(devs),
                       join([@sprintf("%.6g", x) for x in v], ", ")), maximum(devs) <= 1e-12)
    end
    check(@sprintf("%-10s Mw 156.27 / 172.27 g/mol, lambda_a 6, sites H and e on each species", n),
          m.params.Mw.values == [156.27, 172.27] && all(m.params.lambda_a.values .== 6) &&
          m.sites.sites == [["H", "e"], ["H", "e"]] && all(all(m.sites.n_sites[i] .== 1) for i in 1:2))
    e1, e2 = m.params.epsilon_assoc[1, 1][1, 2], m.params.epsilon_assoc[2, 2][1, 2]
    k1, k2 = m.params.bondvol[1, 1][1, 2] * 1e30, m.params.bondvol[2, 2][1, 2] * 1e30
    ca = cross_assoc(m)
    eps_x, K_x = (e1 + e2) / 2, ((cbrt(k1) + cbrt(k2)) / 2)^3
    @printf("  %-10s cross-association H(LM)-e(CA), e(LM)-H(CA): epsilon_HB/k %.6g, %.6g K; K %.6g, %.6g Å³\n", n,
            ca.eps..., ca.K...)
    check(@sprintf("%-10s cross-association = arithmetic mean of epsilon_HB (%.6g K), cube-root mean of K (%.6g Å³)", n,
                   eps_x, K_x),
          (eps_x == 0 ? all(==(0), ca.eps) : all(abs.(collect(ca.eps) ./ eps_x .- 1) .< 1e-8)) &&
          all(abs.(collect(ca.K) ./ K_x .- 1) .< 1e-8))
    for r in cand_rows[end-1:end]
        r["epsilon_HB_cross_K"], r["K_cross_A3"] = ca.eps[1], ca.K[1]
    end
end
write_rows(joinpath(@__DIR__, "CSV", "candidates_check.csv"), cand_rows,
           vcat(["candidate", "species", "Mw_g_mol", "lambda_a"], collect(PARAM_NAMES), [p * "_table" for p in PARAM_NAMES],
                ["max_rel_dev", "epsilon_HB_cross_K", "K_cross_A3"]);
           comments = ["Groups of CSV/parameter_sets.csv (column candidate = group), built with the template of the saft folder by ES_inputs.jl",
                       "max_rel_dev: largest relative deviation of the model's parameters from the table (absolute where the table has 0); group 0 has epsilon_HB = 0 (no association)"])

# ---------------------------------------------------------------------------------------------------------------------
println("\n2. Liquid at the 36 points")
pt_rows = Dict{String,Any}[]
for n in CANDIDATES
    m = models[n]
    mi = load_candidate_iad(n)
    worst_fd, worst_iad, worst_root = 0.0, 0.0, 0.0
    for r in runs, (k, T) in enumerate(r.T)
        L = liquid_props(m, r.p, T, r.x)
        L === nothing && error("$n, $(r.name), $T K: no liquid root")
        Li = liquid_props(mi, r.p, T, r.x)
        # c_p = T (ds/dT)_p by central differences of the total entropy; c_p,ig of the same ideal model
        h = 0.01
        sp(t) = entropy(m, r.p, t, r.x; phase = :liquid)
        cp_fd = T * (sp(T + h) - sp(T - h)) / (2h) - isobaric_heat_capacity(m.idealmodel, r.p, T, r.x)
        # the liquid root must be the stable volume root at (p, T)
        Vs = volume(m, r.p, T, r.x)
        worst_root = max(worst_root, abs(Vs / L.V - 1))
        worst_fd = max(worst_fd, abs(cp_fd / L.cpres - 1))
        worst_iad = max(worst_iad, abs(Li.cpres / L.cpres - 1), abs(Li.s / L.s - 1), abs(Li.kappaT / L.kappaT - 1))
        push!(pt_rows, Dict{String,Any}("candidate" => n, "run" => r.name, "mixture" => r.label, "x_LM" => r.x[1],
            "p_Pa" => r.p, "T_K" => T, "eta_mPa_s" => 1e3 * r.eta[k], "V_m3_mol" => L.V, "rho_kg_m3" => L.rho,
            "s_res_J_mol_K" => L.s, "cp_res_J_mol_K" => L.cpres, "cv_res_J_mol_K" => L.cvres,
            "alpha_p_1_K" => L.alpha, "kappa_T_1_Pa" => L.kappaT, "X_LM" => L.XLM, "X_CA" => L.XCA, "X_all" => L.Xall,
            "m_mix" => r.x[1] * m.params.segment.values[1] + r.x[2] * m.params.segment.values[2]))
        pt_rows[end]["s_s"] = -L.s / (RGAS * pt_rows[end]["m_mix"])
    end
    check(@sprintf("%-3s liquid root is the stable root at every point (largest |V_stable/V_liquid - 1| %.1e)", n, worst_root),
          worst_root < 1e-9)
    check(@sprintf("%-3s c_p,res by central differences of the entropy (largest relative difference %.1e)", n, worst_fd),
          worst_fd < 1e-5)
    check(@sprintf("%-3s s_res, c_p,res, kappa_T with implicit-function derivatives of the association (largest %.1e)", n,
                   worst_iad), worst_iad < 1e-8)
    st = stability(m, runs)
    if group_info(n).eligible
        check(@sprintf("%-3s liquid stable at all 36 points (lowest tpd %.3g at %s, %.0f bar, %.2f K; largest sum z phi %.2g)",
                       n, st.tpd, st.mix, st.p / 1e5, st.T, st.pbubble_rel), st.status == :stable)
    else
        @printf("  %-3s not eligible (%s): liquid %s at the 36 points (lowest tpd %.3g at %s, %.0f bar, %.2f K); the homogeneous liquid is used\n",
                n, group_info(n).failed, st.status, st.tpd, st.mix, st.p / 1e5, st.T)
    end
    for r in filter(r -> r["candidate"] == n, pt_rows)
        r["stability_lowest_tpd"] = st.tpd
    end
    sub = filter(r -> r["candidate"] == n && r["p_Pa"] == 1e5 && r["T_K"] == 313.15, pt_rows)
    for r in sub
        @printf("     %-3s %-6s 313.15 K, 1 bar: rho %.3f kg/m3, s_res %.2f J/mol/K, s^s %.4f, c_p,res %.2f J/mol/K, alpha_p %.4f /kK, kappa_T %.4f /GPa, X LM %.3f CA %.3f\n",
                n, r["mixture"], r["rho_kg_m3"], r["s_res_J_mol_K"], r["s_s"], r["cp_res_J_mol_K"], 1e3 * r["alpha_p_1_K"],
                1e9 * r["kappa_T_1_Pa"], r["X_LM"], r["X_CA"])
    end
end
write_rows(joinpath(@__DIR__, "CSV", "eos_points.csv"), pt_rows,
           ["candidate", "run", "mixture", "x_LM", "p_Pa", "T_K", "eta_mPa_s", "V_m3_mol", "rho_kg_m3", "s_res_J_mol_K",
            "m_mix", "s_s", "cp_res_J_mol_K", "cv_res_J_mol_K", "alpha_p_1_K", "kappa_T_1_Pa", "X_LM", "X_CA", "X_all",
            "stability_lowest_tpd"];
           comments = ["Liquid of each candidate at the 36 viscosity points (EoS liquid root at the measured T and p), by ES_inputs.jl",
                       "s_res = s - s_ig at the same T and V; s_s = -s_res/(R m_mix), m_mix = x_LM m_LM + x_CA m_CA; cp_res = c_p - c_p,ig; cv_res = c_v - c_v,ig",
                       "X_*: fraction of nonbonded sites; stability_lowest_tpd: lowest tangent-plane distance of a second liquid over all 36 points of the candidate"])

# ---------------------------------------------------------------------------------------------------------------------
println("\n3. Zero-density reference of the species of the candidates")
zd_rows = Dict{String,Any}[]
curve_rows = Dict{String,Any}[]
for n in CANDIDATES
    m = models[n]
    pures = CL.split_model(m)
    rows_n = Dict{String,Any}[]
    for (i, pe) in enumerate(pures)
        sp = species_label(n, i)
        c = ce_species(pe)
        pk = y0min_package(c.ce, pe, c.Tc)
        bd = y0min_bounded(c.ce, pe, c.eps)
        # the binary model at x = e_i, as the package evaluates Y0+ of species i, gives the same Y0+ as the pure species
        ce2 = ES.ChapmanEnskog(m.components; userlocations = (; sigma = [c.sigma, c.sigma], epsilon = [c.eps, c.eps], Mw = CL.mw(m)))
        Tt = 2 * c.Tc
        same = abs(ES.viscosity_CE_plus(ce2, m, Tt; i = i) / y0plus(c.ce, pe, Tt) - 1)
        check(@sprintf("%-10s Y0+ at 2 Tc from the binary at x_i = 1 equals that of the pure species (%.1e)", sp, same), same < 1e-10)
        row = Dict{String,Any}("candidate" => n, "species" => sp, "Tc_K" => c.Tc, "pc_MPa" => c.pc / 1e6,
            "sigma_CE_A" => c.sigma, "eps_CE_K" => c.eps, "pkg_status" => String(pk.status), "pkg_Y0min" => pk.Y0min,
            "pkg_Tmin_K" => pk.Tmin, "pkg_Tvisited_min_K" => pk.Tlo, "pkg_Tvisited_max_K" => pk.Thi,
            "bd_status" => String(bd.status), "bd_Y0min" => bd.Y0min, "bd_Tmin_K" => bd.Tmin,
            "valid_Tlo_K" => bd.Tlo, "valid_Tend_K" => bd.Tend)
        kv = findall(isfinite, bd.ys)
        row["Y0plus_lowest_valid"] = isempty(kv) ? NaN : minimum(bd.ys[kv])
        row["T_lowest_valid_K"] = isempty(kv) ? NaN : bd.Ts[kv[argmin(bd.ys[kv])]]
        push!(rows_n, row)
        for (k, T) in enumerate(bd.Ts)
            d = try dTB(pe, T) catch; NaN end
            push!(curve_rows, Dict{String,Any}("candidate" => n, "species" => sp, "T_K" => T, "T_over_Tc" => T / c.Tc,
                                               "Y0plus" => bd.ys[k], "B_plus_TdBdT_m3_mol" => d))
        end
        @printf("  %-10s Tc %7.2f K, pc %6.3f MPa, sigma_CE %.4f Å, eps_CE %7.2f K | package: %-12s Y0+min %.6f at %.4f Tc (T visited %.1f-%.1f K) | bounded: %-8s Y0+min %.6f at %.4f Tc | valid %.3f-%.3f Tc\n",
                sp, c.Tc, c.pc / 1e6, c.sigma, c.eps, pk.status, pk.Y0min, pk.Tmin / c.Tc, pk.Tlo, pk.Thi, bd.status,
                bd.Y0min, bd.Tmin / c.Tc, bd.Tlo / c.Tc, bd.Tend / c.Tc)
        if pk.status == :ok && bd.status == :interior
            check(@sprintf("%-10s package and bounded search agree (relative difference %.1e)", sp, abs(pk.Y0min / bd.Y0min - 1)),
                  abs(pk.Y0min / bd.Y0min - 1) < 1e-6)
        end
    end
    # Y0+min used: the bounded search; the fallback (decision 5) for a species without a minimum: the other species
    for (i, row) in enumerate(rows_n)
        if row["bd_status"] == "interior"
            row["Y0min_used"], row["fallback"] = row["bd_Y0min"], false
        else
            other = rows_n[3-i]
            other["bd_status"] == "interior" || error("$n: neither species has a minimum of Y0+")
            row["Y0min_used"], row["fallback"] = other["bd_Y0min"], true
            @printf("  %-10s no minimum of Y0+ where B + T dB/dT > 0 (lowest valid Y0+ %.4g at %.1f K, %.3f Tc; B + T dB/dT turns negative at %.1f K): fallback Y0+min = %.6f (that of %s)\n",
                    row["species"], row["Y0plus_lowest_valid"], row["T_lowest_valid_K"], row["T_lowest_valid_K"] / row["Tc_K"],
                    row["valid_Tend_K"], row["Y0min_used"], other["species"])
        end
    end
    append!(zd_rows, rows_n)
end
write_rows(joinpath(@__DIR__, "CSV", "zero_density.csv"), zd_rows,
           ["candidate", "species", "Tc_K", "pc_MPa", "sigma_CE_A", "eps_CE_K", "pkg_status", "pkg_Y0min", "pkg_Tmin_K",
            "pkg_Tvisited_min_K", "pkg_Tvisited_max_K", "bd_status", "bd_Y0min", "bd_Tmin_K", "valid_Tlo_K", "valid_Tend_K",
            "Y0plus_lowest_valid", "T_lowest_valid_K", "Y0min_used", "fallback"];
           comments = ["Zero-density reference of the species of each candidate (EntropyScaling 0.4.1, ESFramework), by ES_inputs.jl",
                       "pkg_*: the package's search (LBFGS from 2 Tc, no bounds); bd_*: bounded search on 0.3 <= T/eps_CE <= 400 where B + T dB/dT > 0 (valid_Tlo_K to valid_Tend_K)",
                       "Y0min_used: bounded minimum, or (fallback = true, decision 5) the Y0+min of the other species of the candidate"])
write_rows(joinpath(@__DIR__, "CSV", "y0plus_curves.csv"), curve_rows,
           ["candidate", "species", "T_K", "T_over_Tc", "Y0plus", "B_plus_TdBdT_m3_mol"];
           comments = ["Scaled zero-density viscosity Y0+(T) of each species on the grid of the bounded search (NaN where B + T dB/dT <= 0), by ES_inputs.jl"])

println("\nAll checks passed: ", all(ok), " (", count(ok), " of ", length(ok), ")")
