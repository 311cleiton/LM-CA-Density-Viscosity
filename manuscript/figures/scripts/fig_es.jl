# fig_es.jl: entropy scaling with the four SAFT-VR Mie parameter sets (Sections S6 and S7 of the Supporting Information).
#   fig_es_deviations:  relative deviation of the viscosity from the data, (a, b) at 0.1 MPa (fitted) and (c, d) at 5 MPa
#                       (predicted), LM:CA 1:1 in (a) and (c), 1:2 in (b) and (d). Two columns.
#   fig_cp_terms:       the residual isobaric heat capacity at 313.15 K and 0.1 MPa (cv_terms.csv) split into the
#                       contributions of the four terms of SAFT-VR Mie to c_V,res and the term T V alpha_p^2/kappa_T - R;
#                       (a) 1:1, (b) 1:2. Its c_p,res is checked against that of pressure_terms.csv at 2.55 MPa.
#   fig_cp_required:    c_p,res against temperature: the four sets, the calorimetric value (C_p,m of Bergua et al. minus
#                       the ideal-gas C_p of Joback's method, with the expanded uncertainty of C_p,m) and the value that
#                       the measured pressure effect requires, with the range that the standard uncertainty of the
#                       measured effect gives; (a) 1:1, (b) 1:2.
#   fig_scan_effect:    the pressure effect that entropy scaling predicts for the eligible density-equivalent sets of
#                       the scan (relation of Section S7, with the measured temperature derivative) against the mean
#                       relative deviation of kappa_T, coloured by the mean relative deviation of C_p,m; the four sets
#                       and set 0 (the fit without association, for reference); (a) 1:1, (b) 1:2.
# Reads data/es_points.csv, cv_terms.csv, pressure_terms.csv, cp_res_check.csv, scan_pressure_effect.csv,
# scan_eval.csv, candidates.csv and parameter_sets.csv. Writes figures/fig_es_deviations, fig_cp_terms,
# fig_cp_required and fig_scan_effect (.tif, 300 dpi, and .pdf).
#
# Run from figures/:  julia --project=../../entropy_scaling/julia_env scripts/fig_es.jl

isdefined(Main, :FIGDIR) || include(joinpath(@__DIR__, "common.jl"))
isdefined(Main, :SLOTS) || include(joinpath(@__DIR__, "figstyle.jl"))
isdefined(Main, :RGAS) || include(joinpath(@__DIR__, "fig_pressure_effect.jl"))   # RGAS, DP, U_P_MPA, EFFECT_LABEL

const T_TERMS_ES = 313.15                          # K, the temperature of Fig. 5 and Table S12
const SCAN_CLIP_CP = 40.0                          # %, colour scale of the heat capacity in fig_scan_effect
const DIVERGING_CP = ["#104281", "#3987e5", "#9ec5f4", "#f0efec", "#f2a7a6", "#e34948", "#9e2322"]   # as in fig_scan
const REF0 = "#0b0b0b"                             # set 0, the fit without association (reference)

function fig_es_deviations()
    esp = readdata("es_points.csv")
    esp = esp[(esp.variant .== "full") .& in.(esp.candidate, Ref(SETS)), :]
    check(nrow(esp) == 36 * length(SETS), "es_points.csv: 36 points for each of the $(length(SETS)) sets")
    fig, axes = subplots(2, 2, figsize = (TWO_COLUMNS, 4.6), sharex = true)
    for (i, p) in enumerate((P_LOW, P_HIGH)), (k, mix) in enumerate(MIXTURES_MS)
        ax = axes[i, k]
        ax.axhline(0, color = AXIS, lw = 0.7, zorder = 2)
        for n in SETS
            r = sort(esp[(esp.candidate .== n) .& (esp.mixture .== mix) .& (esp.p_Pa .== p), :], :T_K)
            # the deviation of the file is that of the viscosities it lists
            d = maximum(abs.(100 .* (r.eta_model_mPa_s ./ r.eta_exp_mPa_s .- 1) .- r.dev_pct))
            check(nrow(r) == 9 && d < 1e-6, @sprintf("set %s, LM:CA %s, %.1f MPa: 9 points, deviations as listed (within %.0e)",
                                                     n, mix, p / 1e6, d))
            ax.plot(r.T_K, r.dev_pct, color = COLOR[n], ls = DASH[n], lw = 1.0, marker = MARK[mix], ms = 3.4,
                    mfc = p == P_LOW ? COLOR[n] : "white", mec = COLOR[n], mew = 0.8, zorder = 3)
            record!(@sprintf("(%s) LM:CA %s, %s MPa", 'a' + 2 * (i - 1) + k - 1, mix, p == P_LOW ? "0.1" : "5"),
                    "set $n", "T (K)" => r.T_K, "RD of η (%)" => r.dev_pct)
        end
        p == P_LOW ? ax.set_ylim(-0.3, 0.3) : ax.set_ylim(0, 8)
        ax.set_xlim(290, 336)
        i == 2 && ax.set_xlabel(L"$T$ (K)")
        panel_title!(ax, @sprintf("(%s) LM:CA %s, %s MPa", 'a' + 2 * (i - 1) + k - 1, mix, p == P_LOW ? "0.1" : "5"))
        clean!(ax)
    end
    axes[1, 1].set_ylabel(L"Relative deviation of $\eta$ (%)")
    axes[2, 1].set_ylabel(L"Relative deviation of $\eta$ (%)")
    h = [handle_line(color = COLOR[n], ls = DASH[n], lw = 1.0) for n in SETS]
    fig.legend(h, SETS, loc = "lower center", ncol = length(SETS), bbox_to_anchor = (0.5, 0.0), handlelength = 2.4,
               columnspacing = 1.6)
    fig.tight_layout(rect = (0, 0.05, 1, 1), h_pad = 1.2, w_pad = 2.0)
    save_figure(fig, "fig_es_deviations")
end

function fig_cp_terms(; T0 = T_TERMS_ES)
    cv = readdata("cv_terms.csv")
    pt = readdata("pressure_terms.csv")
    parts = [("cv_hs_J_mol_K", "Hard\nsphere"), ("cv_disp_J_mol_K", "Dispersion"), ("cv_chain_J_mol_K", "Chain"),
             ("cv_assoc_J_mol_K", "Association"),
             ("cp_minus_cv_res_J_mol_K", L"$TV_\mathrm{m}\alpha_p^2/\kappa_T$" * "\n" * L"$-\ R$"),
             ("cp_res_J_mol_K", L"$c_{p,\mathrm{res}}$")]
    fig, axes = subplots(1, 2, figsize = (TWO_COLUMNS, 2.9), sharey = true)
    width = 0.8 / length(SETS)
    for (k, mix) in enumerate(MIXTURES_MS)
        ax = axes[k]
        ax.axhline(0, color = AXIS, lw = 0.7, zorder = 2)
        for (j, n) in enumerate(SETS)
            r = only(eachrow(cv[(cv.candidate .== n) .& (cv.mixture .== mix) .& (abs.(cv.T_K .- T0) .< 1e-6), :]))
            q = only(eachrow(pt[(pt.candidate .== n) .& (pt.mixture .== mix) .& (abs.(pt.T_K .- T0) .< 1e-6), :]))
            vals = [r[Symbol(c)] for (c, _) in parts]
            # the terms add up to c_V,res and c_p,res (0.1 MPa); c_p,res differs from that of pressure_terms.csv (2.55 MPa)
            # by the pressure dependence alone
            s_cv = sum(vals[1:4]) - r.cv_res_J_mol_K
            s_cp = vals[5] + r.cv_res_J_mol_K - r.cp_res_J_mol_K
            check(abs(s_cv) < 1e-6 && abs(s_cp) < 1e-6 && abs(r.cp_res_J_mol_K / q.cp_res_J_mol_K - 1) < 5e-3,
                  @sprintf("set %s, LM:CA %s, %.2f K: the terms add up (%.0e, %.0e); c_p,res %.1f J/mol/K at 0.1 MPa (%.1f at 2.55 MPa)",
                           n, mix, T0, s_cv, s_cp, r.cp_res_J_mol_K, q.cp_res_J_mol_K))
            x = collect(0:length(parts)-1) .+ (j - (length(SETS) + 1) / 2) * width
            ax.bar(x, vals, width = width * 0.92, color = COLOR[n], edgecolor = "white", linewidth = 0.4, zorder = 3,
                   hatch = endswith(n, "2") ? "////" : nothing)
            record!(@sprintf("(%s) LM:CA %s, %.2f K, 0.1 MPa", 'a' + k - 1, mix, T0), "set $n",
                    "term" => ["hard sphere (c_V,res)", "dispersion (c_V,res)", "chain (c_V,res)",
                               "association (c_V,res)", "T V_m α_p²/κ_T − R", "c_p,res"],
                    "contribution (J mol⁻¹ K⁻¹)" => vals)
        end
        ax.set_xticks(0:length(parts)-1)
        ax.set_xticklabels([l for (_, l) in parts], fontsize = 7)
        ax.tick_params(axis = "x", length = 0)
        ax.grid(axis = "x", visible = false)
        ax.set_ylim(-10, 120)
        panel_title!(ax, @sprintf("(%s) LM:CA %s, %.2f K, 0.1 MPa", 'a' + k - 1, mix, T0))
        clean!(ax)
    end
    axes[1].set_ylabel(L"Contribution (J mol$^{-1}$ K$^{-1}$)")
    mpatches = pyimport("matplotlib.patches")
    h = [mpatches.Patch(facecolor = COLOR[n], edgecolor = "white", hatch = endswith(n, "2") ? "////" : nothing)
         for n in SETS]
    fig.legend(h, SETS, loc = "lower center", ncol = length(SETS), bbox_to_anchor = (0.5, 0.0), handlelength = 1.6,
               columnspacing = 1.6)
    fig.tight_layout(rect = (0, 0.07, 1, 1), w_pad = 2.0)
    save_figure(fig, "fig_cp_terms")
end

"""The pressure effect (%) that the relation of entropy scaling gives for c_p,res = c, with V_m, alpha_p and kappa_T of
the row r of pressure_terms.csv and the measured temperature derivative of the viscosity (Section S7)."""
function effect_of_cp(r, c)
    T, V, a, kT = r.T_K, r.V_m3_mol, r.alpha_p_1_K, r.kappa_T_1_Pa
    LT = r.dlneta_dT_data_1_K + 2 / 3 * a - 1 / (2 * T)
    return 100 * expm1((2 / 3 * kT - LT * T * (V * a - RGAS * kT) / (c + RGAS - RGAS * T * a)) * DP)
end

"The c_p,res for which the relation gives the effect e (%), by bisection (the effect falls as c_p,res rises)."
function cp_for_effect(r, e; lo = 1.0, hi = 5000.0)
    (effect_of_cp(r, lo) - e) * (effect_of_cp(r, hi) - e) < 0 || return NaN
    for _ in 1:200
        mid = (lo + hi) / 2
        (effect_of_cp(r, mid) > e) ? (lo = mid) : (hi = mid)
    end
    return (lo + hi) / 2
end

function fig_cp_required()
    pt = readdata("pressure_terms.csv")
    cal = readdata("cp_res_check.csv")
    fig, axes = subplots(1, 2, figsize = (TWO_COLUMNS, 2.9), sharey = true)
    for (k, mix) in enumerate(MIXTURES_MS)
        ax = axes[k]
        tag = "($('a' + k - 1)) LM:CA $mix"
        cq = "c_p,res (J mol⁻¹ K⁻¹)"
        for n in SETS
            r = sort(pt[(pt.candidate .== n) .& (pt.mixture .== mix), :], :T_K)
            ax.plot(r.T_K, r.cp_res_J_mol_K, color = COLOR[n], ls = DASH[n], lw = 1.1, zorder = 3)
            record!(tag, "set $n (2.55 MPa)", "T (K)" => r.T_K, cq => r.cp_res_J_mol_K)
        end
        c = sort(cal[cal.mixture .== mix, :], :T_K)
        d = maximum(abs.(c.Cp_m_J_mol_K .- c.cp_ig_mix_J_mol_K .- c.cp_res_cal_J_mol_K))
        check(d < 1e-6, @sprintf("LM:CA %s: calorimetric c_p,res = C_p,m - C_p,ig at %d temperatures (within %.0e)", mix,
                                 nrow(c), d))
        ax.errorbar(c.T_K, c.cp_res_cal_J_mol_K, yerr = c.U_Cp_J_mol_K, ls = "none", marker = MARK[mix], ms = 3.6,
                    mfc = LITCOLOR["Bergua 2022"], mec = "white", mew = 0.4, ecolor = LITCOLOR["Bergua 2022"],
                    elinewidth = 0.6, capsize = 1.5, zorder = 4)
        record!(tag, "calorimetric c_p,res (bars: expanded uncertainty U of C_p,m of Bergua et al.)", "T (K)" => c.T_K,
                cq => c.cp_res_cal_J_mol_K, "U(C_p,m) (J mol⁻¹ K⁻¹)" => c.U_Cp_J_mol_K)
        # the c_p,res that the measured effect requires, with the range that its standard uncertainty gives
        rb = sort(pt[(pt.candidate .== SETS[1]) .& (pt.mixture .== mix), :], :T_K)
        req, lo, hi = Float64[], Float64[], Float64[]
        for r in eachrow(rb)
            e, u = r.effect_data_pct, r.effect_data_pct * U_P_MPA / (DP / 1e6)
            c0 = cp_for_effect(r, e)
            push!(req, c0)
            push!(lo, cp_for_effect(r, e + u))
            push!(hi, cp_for_effect(r, e - u))
        end
        d = maximum(abs.(req .- rb.cp_res_required_J_mol_K))
        check(d < 0.05 && all(isfinite, lo) && all(isfinite, hi),
              @sprintf("LM:CA %s: the bisection reproduces the required c_p,res of pressure_terms.csv within %.0e J/mol/K; with the effect raised by its standard uncertainty, %.0f-%.0f J/mol/K",
                       mix, d, minimum(lo), maximum(lo)))
        ax.errorbar(rb.T_K, req, yerr = [req .- lo, hi .- req], ls = "none", marker = "*", ms = 6.5, color = INK,
                    ecolor = INK, elinewidth = 0.6, capsize = 1.5, zorder = 5)
        record!(tag, "c_p,res required by the measured effect (bars: with the effect raised and lowered by its standard " *
                "uncertainty)", "T (K)" => rb.T_K, cq => req, "lower end (J mol⁻¹ K⁻¹)" => lo, "upper end (J mol⁻¹ K⁻¹)" => hi)
        ax.set_xlim(288, 341)
        ax.set_ylim(0, 350)
        ax.set_xlabel(L"$T$ (K)")
        panel_title!(ax, "($('a' + k - 1)) LM:CA $mix")
        clean!(ax)
    end
    axes[1].set_ylabel(L"$c_{p,\mathrm{res}}$ (J mol$^{-1}$ K$^{-1}$)")
    h = Any[handle_line(color = COLOR[n], ls = DASH[n], lw = 1.1) for n in SETS]
    lab = copy(SETS)
    push!(h, handle_marker("o"; ms = 3.6, mfc = LITCOLOR["Bergua 2022"], mec = "white", mew = 0.4))
    push!(lab, "calorimetric")
    push!(h, handle_marker("*"; ms = 6.5, color = INK))
    push!(lab, "required by the data")
    fig.legend(h, lab, loc = "lower center", ncol = length(h), bbox_to_anchor = (0.5, 0.0), handlelength = 2.2,
               columnspacing = 1.4)
    fig.tight_layout(rect = (0, 0.07, 1, 1), w_pad = 2.0)
    save_figure(fig, "fig_cp_required")
end

function fig_scan_effect()
    sp = readdata("scan_pressure_effect.csv")
    ev = readdata("scan_eval.csv")
    cand = readdata("candidates.csv")
    ps = readdata("parameter_sets.csv")
    pt = readdata("pressure_terms.csv")
    sp.id = string.(sp.id)
    sc = sp[(sp.source .== "scan") .& (string.(sp.eligible) .== "true"), :]
    el = ev[string.(ev.eligible) .== "true", :]
    check(nrow(sc) == nrow(el) && Set(string.(sc.id)) == Set(string.(el.start)),
          "scan_pressure_effect.csv holds the $(nrow(sc)) eligible density-equivalent points of scan_eval.csv")
    evi = Dict(string(r.start) => r for r in eachrow(el))
    meas = Dict(m => sum(pt[(pt.candidate .== SETS[1]) .& (pt.mixture .== m), :effect_data_pct]) / 9 for m in MIXTURES_MS)
    kt(r) = (r.RDkT_mean_1_1 + r.RDkT_mean_1_2) / 2
    cmap = mcolors.LinearSegmentedColormap.from_list("diverging_cp", DIVERGING_CP)
    norm = mcolors.Normalize(-SCAN_CLIP_CP, SCAN_CLIP_CP)
    fig, axes = subplots(1, 2, figsize = (TWO_COLUMNS, 3.1), sharey = true)
    sca = nothing
    for (k, mix) in enumerate(MIXTURES_MS)
        key = replace(mix, ":" => "_")
        ax = axes[k]
        x = kt.(eachrow(sc))
        y = sc[!, Symbol("effect_mean_$(key)_pct")]
        c = [evi[id][Symbol("RDCp_mean_$key")] for id in sc.id]
        check(all(abs.(x .- [(evi[id].RDkT_mean_1_1 + evi[id].RDkT_mean_1_2) / 2 for id in sc.id]) .< 1e-3),
              "LM:CA $mix: kappa_T of scan_pressure_effect.csv = scan_eval.csv")
        u = meas[mix] * U_P_MPA / (DP / 1e6)
        ax.axhspan(meas[mix] - u, meas[mix] + u, color = "#e8e7e2", lw = 0, zorder = 1)
        ax.axhline(meas[mix], color = INK, lw = 0.8, ls = (0, (4, 2)), zorder = 2)
        ax.axvline(0, color = AXIS, lw = 0.7, zorder = 2)
        tag = "($('a' + k - 1)) LM:CA $mix"
        xq, yq = "mean RD of κ_T (%)", "predicted Δ_p (%)"
        record!(tag, "measured effect (dashed line) and its standard uncertainty u (band)", "Δ_p (%)" => [meas[mix]],
                "u(Δ_p) (%)" => [u])
        order = sortperm(abs.(c))                          # the points of largest deviation of C_p,m drawn last
        sca = ax.scatter(x[order], y[order], c = clamp.(c[order], -SCAN_CLIP_CP, SCAN_CLIP_CP), cmap = cmap, norm = norm,
                         s = 6, linewidths = 0.25, edgecolors = "#8a8984", zorder = 3)
        record!(tag, "eligible density-equivalent sets of the scan (color: mean RD of C_p,m, scale clipped at " *
                "±$(Int(SCAN_CLIP_CP)) %)", xq => x[order], yq => y[order], "mean RD of C_p,m (%)" => c[order])
        gs = Dict(n => only(eachrow(sp[(sp.source .== "group") .& (sp.id .== n), :])) for n in vcat(SETS, ["0"]))
        record!(tag, "parameter sets (stars: within Φ_ρ,ref; diamond: within the second tolerance)", "set" => SETS,
                xq => [kt(gs[n]) for n in SETS], yq => [gs[n][Symbol("effect_mean_$(key)_pct")] for n in SETS])
        record!(tag, "set 0, without association (cross)", xq => [kt(gs["0"])],
                yq => [gs["0"][Symbol("effect_mean_$(key)_pct")]])
        say(@sprintf("LM:CA %s: %d eligible sets; effect %.2f-%.2f %% (measured %.2f %%, u %.2f %%)", mix, length(y),
                     minimum(y), maximum(y), meas[mix], u))
        for n in vcat(SETS, ["0"])
            g = only(eachrow(sp[(sp.source .== "group") .& (sp.id .== n), :]))
            if n == "0"
                ax.scatter([kt(g)], [g[Symbol("effect_mean_$(key)_pct")]], marker = "X", s = 40, c = REF0,
                           edgecolors = "white", linewidths = 0.5, zorder = 5)
            else
                second = endswith(n, "2")
                ax.scatter([kt(g)], [g[Symbol("effect_mean_$(key)_pct")]], marker = second ? "D" : "*",
                           s = second ? 30 : 85, c = COLOR[n], edgecolors = INK, linewidths = 0.6, zorder = second ? 5 : 4)
                cr = only(eachrow(cand[cand.name .== "bin_$n", :]))
                check(abs(kt(g) - (cr.RDkT_mean_1_1 + cr.RDkT_mean_1_2) / 2) < 1e-3,
                      "set $n: kappa_T of scan_pressure_effect.csv = candidates.csv")
            end
        end
        r0 = only(eachrow(ps[string.(ps.group) .== "0", :]))
        g0 = only(eachrow(sp[(sp.source .== "group") .& (sp.id .== "0"), :]))
        check(abs(kt(g0) - (r0.RDkT_mean_1_1 + r0.RDkT_mean_1_2) / 2) < 1e-3, "set 0: kappa_T of scan_pressure_effect.csv = parameter_sets.csv")
        ax.set_xlim(-90, 130)
        ax.set_ylim(0, 22)
        ax.set_xlabel(L"Mean relative deviation of $\kappa_T$ (%)")
        panel_title!(ax, "($('a' + k - 1)) LM:CA $mix")
        clean!(ax)
    end
    axes[1].set_ylabel(L"Predicted $100\,[\eta(5\ \mathrm{MPa})/\eta(0.1\ \mathrm{MPa}) - 1]$")
    # legend in the upper left of (a): the sets are told apart by colour and marker
    mpatches = pyimport("matplotlib.patches")
    h = Any[handle_marker("o"; ms = 3, mfc = "#c9c8c2", mec = "#8a8984", mew = 0.3)]
    lab = ["eligible sets of the scan"]
    for n in SETS
        second = endswith(n, "2")
        push!(h, handle_marker(second ? "D" : "*"; ms = second ? 4.5 : 7, mfc = COLOR[n], mec = INK, mew = 0.6))
        push!(lab, n)
    end
    push!(h, handle_marker("X"; ms = 5.5, mfc = REF0, mec = "white", mew = 0.5))
    push!(lab, "0 (no association)")
    push!(h, handle_line(color = INK, lw = 0.8, ls = (0, (4, 2))))
    push!(lab, "measured")
    push!(h, mpatches.Patch(facecolor = "#e8e7e2", edgecolor = "none"))
    push!(lab, L"measured $\pm\,u$")
    axes[1].legend(h, lab, loc = "upper left", handlelength = 1.6, labelspacing = 0.3, fontsize = 6.8)
    fig.tight_layout(rect = (0, 0, 0.9, 1), w_pad = 2.0)
    cax = fig.add_axes((0.915, 0.2, 0.014, 0.66))
    cb = fig.colorbar(sca, cax = cax, extend = "both")
    cb.set_label(L"Mean relative deviation of $C_{p,\mathrm{m}}$ (%)", color = TEXT)
    cb.outline.set_edgecolor(AXIS)
    cb.ax.tick_params(length = 2, width = 0.6, color = MUTED, labelcolor = TEXT, labelsize = 7)
    save_figure(fig, "fig_scan_effect")
end

if abspath(PROGRAM_FILE) == @__FILE__
    open_log("fig_es")
    setup_style()
    fig_es_deviations()
    fig_cp_terms()
    fig_cp_required()
    fig_scan_effect()
    close_log()
end
