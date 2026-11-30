# fig_pressure_effect.jl: the pressure effect on the viscosity, 100 [eta(5 MPa)/eta(0.1 MPa) - 1].
#   fig_pressure_effect:   against temperature for each mixture: data (bars: standard uncertainty from the pressure,
#                          Section 2.4), the parameter sets (entropy scaling fitted at 0.1 MPa), and entropy scaling
#                          with the calorimetric residual heat capacity.
#   fig_effect_vs_cpres:   at 313.15 K, against the residual isobaric heat capacity c_p,res: the relation of entropy
#                          scaling (Eq. for (dT/dp) at constant s_res; V, alpha_p, kappa_T of the first set and the
#                          measured temperature derivative), the sets, the calorimetric c_p,res and the c_p,res that the
#                          data require.
# Reads data/pressure_terms.csv. Two columns, one panel per mixture (1:1 and 1:2). The calorimetric curve and the
# relation of panel (b) use the properties of the first set of the table (SETS[1]).
#
# Run from figures/:  julia --project=../../entropy_scaling/julia_env scripts/fig_pressure_effect.jl

isdefined(Main, :FIGDIR) || include(joinpath(@__DIR__, "common.jl"))
isdefined(Main, :SLOTS) || include(joinpath(@__DIR__, "figstyle.jl"))

const RGAS = 8.31446261815324
const DP = P_HIGH - P_LOW
# standard uncertainty of the pressure at 5 MPa (Section 2.4 of the manuscript): manometer of accuracy class 2.5 over a
# span of 60 MPa, rectangular distribution. With the viscosity linear in pressure, u(effect) = effect u(p)/(p2 - p1);
# the bars of the data in Fig. 4 (added 2026-11-24, task 5)
const U_P_MPA = 2.5 / 100 * 60.0 / sqrt(3)
const EFFECT_LABEL = L"$100\,[\eta(5\ \mathrm{MPa})/\eta(0.1\ \mathrm{MPa}) - 1]$"

function fig_pressure_effect()
    pt = readdata("pressure_terms.csv")
    visc = read_runs(joinpath(DATA, "raw-visc-data.csv"))
    # the measured effect of the table is that of the data file
    worst = 0.0
    for r in eachrow(pt[(pt.candidate .== SETS[1]) .& in.(pt.mixture, Ref(MIXTURES_MS)), :])
        lo = visc[(visc.mixture .== r.mixture) .& (visc.p_Pa .== P_LOW) .& (tkey.(visc.T_K) .== tkey(r.T_K)), :value]
        hi = visc[(visc.mixture .== r.mixture) .& (visc.p_Pa .== P_HIGH) .& (tkey.(visc.T_K) .== tkey(r.T_K)), :value]
        worst = max(worst, abs(100 * (only(hi) / only(lo) - 1) - r.effect_data_pct))
    end
    check(worst < 1e-9, @sprintf("measured pressure effect of pressure_terms.csv = data file (%.1e points)", worst))

    fig, axes = subplots(1, 2, figsize = (TWO_COLUMNS, 2.7), sharey = true)
    for (k, mix) in enumerate(MIXTURES_MS)
        ax = axes[k]
        tag = "($('a' + k - 1)) LM:CA $mix"
        for n in SETS
            r = pt[(pt.candidate .== n) .& (pt.mixture .== mix), :]
            ax.plot(r.T_K, r.effect_model_pct, color = COLOR[n], ls = DASH[n], lw = 1.1, zorder = 3)
            record!(tag, "entropy scaling, set $n", "T (K)" => r.T_K, "Δ_p (%)" => r.effect_model_pct)
        end
        r = pt[(pt.candidate .== SETS[1]) .& (pt.mixture .== mix), :]
        ax.plot(r.T_K, r.effect_ES_cal_pct, color = INK, ls = (0, (1.5, 1.5)), lw = 1.1, zorder = 4)
        record!(tag, "entropy scaling with the calorimetric c_p,res (V_m, α_p and κ_T of set $(SETS[1]))",
                "T (K)" => r.T_K, "Δ_p (%)" => r.effect_ES_cal_pct)
        ax.errorbar(r.T_K, r.effect_data_pct, yerr = r.effect_data_pct .* (U_P_MPA / (DP / 1e6)), ls = "none",
                    marker = MARK[mix], ms = 4.2, mfc = INK, mec = INK, ecolor = INK, elinewidth = 0.6, capsize = 1.5,
                    zorder = 5)
        record!(tag, "data (bars: standard uncertainty u from the measured pressure)", "T (K)" => r.T_K,
                "Δ_p (%)" => r.effect_data_pct, "u(Δ_p) (%)" => r.effect_data_pct .* (U_P_MPA / (DP / 1e6)))
        panel_title!(ax, tag)
        ax.set_xlabel(L"$T$ (K)")
        ax.set_ylim(0, 14)
        clean!(ax)
    end
    axes[1].set_ylabel(EFFECT_LABEL)
    h = [handle_line(color = COLOR[n], ls = DASH[n], lw = 1.1) for n in SETS]
    lab = copy(SETS)
    push!(h, handle_line(color = INK, ls = (0, (1.5, 1.5)), lw = 1.1))
    push!(h, handle_marker("o"; ms = 4.2, mfc = INK, mec = INK))
    append!(lab, [L"calorimetric $c_{p,\mathrm{res}}$", "data"])
    fig.legend(h, lab, loc = "lower center", ncol = length(SETS) + 2, bbox_to_anchor = (0.5, 0.0), handlelength = 2.4,
               columnspacing = 1.4)
    fig.tight_layout(rect = (0, 0.09, 1, 1))
    save_figure(fig, "fig_pressure_effect")
end

function fig_effect_vs_cpres(; T0 = 313.15)
    pt = readdata("pressure_terms.csv")
    fig, axes = subplots(1, 2, figsize = (TWO_COLUMNS, 2.7), sharey = true)
    for (k, mix) in enumerate(MIXTURES_MS)
        ax = axes[k]
        rb = only(eachrow(pt[(pt.candidate .== SETS[1]) .& (pt.mixture .== mix) .& (abs.(pt.T_K .- T0) .< 1e-6), :]))
        V, a, kT = rb.V_m3_mol, rb.alpha_p_1_K, rb.kappa_T_1_Pa
        LT = rb.dlneta_dT_data_1_K + 2 / 3 * a - 1 / (2 * T0)       # (d ln eta~/dT)_p of the data
        effect(c) = 100 * expm1((2 / 3 * kT - LT * T0 * (V * a - RGAS * kT) / (c + RGAS - RGAS * T0 * a)) * DP)
        # the relation reproduces the stored effect with the calorimetric c_p,res, and the c_p,res that the data require
        # (the CSV keeps 10 significant digits, and the required c_p,res comes from a bisection)
        d_cal = abs(effect(rb.cp_res_cal_J_mol_K) - rb.effect_ES_cal_pct)
        d_req = abs(effect(rb.cp_res_required_J_mol_K) - rb.effect_data_pct)
        check(d_cal < 1e-6 && d_req < 1e-3,
              @sprintf("%s: the relation gives the calorimetric effect %.2f %% (within %.0e) and, at the required c_p,res of %.0f J/mol/K, the measured %.2f %% (within %.0e)",
                       mix, rb.effect_ES_cal_pct, d_cal, rb.cp_res_required_J_mol_K, rb.effect_data_pct, d_req))
        tag = @sprintf("(%s) LM:CA %s, %.2f K", 'a' + k - 1, mix, T0)
        cs = collect(40.0:2.0:300.0)
        ax.plot(cs, effect.(cs), color = INK2, lw = 0.9, zorder = 2)
        record!(tag, "entropy scaling (line; V_m, α_p and κ_T of set $(SETS[1]), measured temperature derivative)",
                "c_p,res (J mol⁻¹ K⁻¹)" => cs, "Δ_p (%)" => effect.(cs))
        ax.axhline(rb.effect_data_pct, color = INK, lw = 0.8, ls = (0, (4, 2)), zorder = 2)
        record!(tag, "measured effect (dashed line)", "Δ_p (%)" => [rb.effect_data_pct])
        rs = [only(eachrow(pt[(pt.candidate .== n) .& (pt.mixture .== mix) .& (abs.(pt.T_K .- T0) .< 1e-6), :]))
              for n in SETS]
        for (n, r) in zip(SETS, rs)
            ax.plot([r.cp_res_J_mol_K], [r.effect_model_pct], ls = "none", marker = "o", ms = 5, mfc = COLOR[n],
                    mec = "white", mew = 0.7, zorder = 4)
        end
        record!(tag, "parameter sets (circles)", "set" => SETS, "c_p,res (J mol⁻¹ K⁻¹)" => [r.cp_res_J_mol_K for r in rs],
                "Δ_p (%)" => [r.effect_model_pct for r in rs])
        ax.plot([rb.cp_res_cal_J_mol_K], [rb.effect_ES_cal_pct], ls = "none", marker = "D", ms = 4.5, mfc = "white",
                mec = INK, mew = 1.0, zorder = 5)
        record!(tag, "calorimetric c_p,res (diamond)", "c_p,res (J mol⁻¹ K⁻¹)" => [rb.cp_res_cal_J_mol_K],
                "Δ_p (%)" => [rb.effect_ES_cal_pct])
        ax.plot([rb.cp_res_required_J_mol_K], [rb.effect_data_pct], ls = "none", marker = "*", ms = 7.5, color = INK,
                zorder = 5)
        record!(tag, "c_p,res required by the measured effect (star)", "c_p,res (J mol⁻¹ K⁻¹)" => [rb.cp_res_required_J_mol_K],
                "Δ_p (%)" => [rb.effect_data_pct])
        panel_title!(ax, tag)
        ax.set_xlabel(L"$c_{p,\mathrm{res}}$ (J mol$^{-1}$ K$^{-1}$)")
        ax.set_xlim(40, 300)
        ax.set_ylim(0, 14)
        clean!(ax)
    end
    axes[1].set_ylabel(EFFECT_LABEL)
    h = [handle_marker("o"; ms = 5, mfc = COLOR[n], mec = "white") for n in SETS]
    lab = copy(SETS)
    push!(h, handle_line(color = INK2, lw = 0.9))
    push!(h, handle_marker("D"; ms = 4.5, mfc = "white", mec = INK, mew = 1.0))
    push!(h, handle_line(color = INK, lw = 0.8, ls = (0, (4, 2))))
    push!(h, handle_marker("*"; ms = 7.5, color = INK))
    append!(lab, ["entropy scaling", "calorimetric", "data", "required"])
    fig.legend(h, lab, loc = "lower center", ncol = length(SETS) + 4, bbox_to_anchor = (0.5, 0.0), handlelength = 2.0,
               columnspacing = 1.2)
    fig.tight_layout(rect = (0, 0.09, 1, 1))
    save_figure(fig, "fig_effect_vs_cpres")
end

if abspath(PROGRAM_FILE) == @__FILE__
    open_log("fig_pressure_effect")
    setup_style()
    fig_pressure_effect()
    fig_effect_vs_cpres()
    close_log()
end
