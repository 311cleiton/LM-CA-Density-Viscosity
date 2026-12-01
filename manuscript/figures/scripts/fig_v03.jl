# fig_v03.jl: the figures that manuscript v03 adds or merges (group 17 of TODO.md, reports/2026-11-30-TODO-manuscript-v03-LM-CA.md,
# tasks 1.2 and 1.5). The figures of v02 stay as they are (their scripts are unchanged), so that v02 can be rebuilt.
#   fig_data:      Fig. 1 of v03, two columns: (a) density of LM:CA at 0.1 MPa with the literature and SAFT-VR Mie (as
#                  fig_density.jl), (b, c) viscosity of 1:1 and 1:2 at 0.1 and 5 MPa with entropy scaling (as
#                  fig_viscosity.jl). The merge of Figs. 1 and 2 of v02 (item 11 of an internal review).
#   fig_cp_slope:  Fig. 3 of v03: (a, b) the molar heat capacity against temperature of set T and of set B,
#                  with the data of Bergua et al. (cp_curves.csv; added in
#                  the second update of v03, 1 December 2026, at the authors' request); (c, d) the slope of the molar heat
#                  capacity from 293 to 333 K of every eligible set of the scan, by class of association, for 1:1 and
#                  1:2, with the measured slope, the four parameter sets and the set with chemically typical association
#                  (set T, typical_sets.csv).
#   fig_effect:    Fig. 4 of v03, the merge of Figs. 4 and 5 of v02: the effect of pressure on the viscosity (a, b)
#                  against temperature and (c, d) against c_p,res at 313.15 K (as fig_pressure_effect.jl).
# Reads data/ (prepare_data.jl, model_density.jl). Run through make_figures.jl, or alone from figures/:
#   julia --project=../../entropy_scaling/julia_env scripts/fig_v03.jl

isdefined(Main, :FIGDIR) || include(joinpath(@__DIR__, "common.jl"))
isdefined(Main, :SLOTS) || include(joinpath(@__DIR__, "figstyle.jl"))
isdefined(Main, :viscosity_panel!) || include(joinpath(@__DIR__, "fig_viscosity.jl"))
isdefined(Main, :fig_density) || include(joinpath(@__DIR__, "fig_density.jl"))
isdefined(Main, :fig_pressure_effect) || include(joinpath(@__DIR__, "fig_pressure_effect.jl"))
using Random

const T_SET = "T1"                 # the set with chemically typical association (typical_sets.csv), "set T" in the text

# ------------------------------------------------------------------------------------------------ Fig. 1: the data
function density_panel!(ax, rho, cur, lit; panel = "(a) density, 0.1 MPa")
    line_set = SETS[1]
    for mix in MIXTURES_MS
        c = cur[(cur.set .== line_set) .& (cur.mixture .== mix) .& (T_LINE[1] .<= cur.T_K .<= T_LINE[2]), :]
        ax.plot(c.T_K, c.rho_kg_m3, color = INK2, lw = 0.9, zorder = 2)
        record!(panel, "SAFT-VR Mie, set $line_set, LM:CA $mix", "T (K)" => c.T_K, "ρ (kg m⁻³)" => c.rho_kg_m3)
        d = rho[rho.mixture .== mix, :]
        ax.plot(d.T_K, d.value, ls = "none", marker = MARK[mix], ms = MS_OURS[mix], mfc = "none", mec = INK, mew = 0.8,
                zorder = 3)
        record!(panel, "this work, LM:CA $mix", "T (K)" => d.T_K, "ρ (kg m⁻³)" => d.value)
    end
    for s in LIT_FIG1, mix in MIXTURES_MS
        d = lit[(lit.source .== s) .& (lit.mixture .== mix), :]
        nrow(d) == 0 && continue
        ax.plot(d.T_K, d.rho_exp_kg_m3, ls = "none", marker = MARK[mix], ms = 3.0, mfc = LITCOLOR[s], mec = "white",
                mew = 0.4, zorder = 4)
        record!(panel, "$(LIT_LABEL[s]), LM:CA $mix", "T (K)" => d.T_K, "ρ (kg m⁻³)" => d.rho_exp_kg_m3)
    end
    ax.set_xlim(288, 347)
    ax.set_ylim(858, 905)
    ax.set_xlabel(L"$T$ (K)")
    ax.set_ylabel(L"$\rho$ (kg m$^{-3}$)")
    clean!(ax)
    h = [handle_marker(MARK[m]; ms = MS_OURS[m], mfc = "none", mec = INK, mew = 0.8) for m in MIXTURES_MS]
    lab = ["LM:CA " * m for m in MIXTURES_MS]
    for s in LIT_FIG1
        push!(h, handle_marker("o"; ms = 3.6, mfc = LITCOLOR[s], mec = "white", mew = 0.4))
        push!(lab, replace(LIT_LABEL[s], ", DL-menthol" => ",\nDL-menthol"))
    end
    push!(h, handle_line(color = INK2, lw = 0.9))
    push!(lab, "SAFT-VR Mie")
    ax.legend(h, lab, loc = "lower left", handlelength = 1.8, labelspacing = 0.3)
end

function fig_data()
    rho = read_runs(joinpath(DATA, "raw-rho-data.csv"))
    rho = rho[in.(rho.mixture, Ref(MIXTURES_MS)), :]
    cur = readdata("saft_density_curves.csv")
    pts = readdata("saft_density_points.csv")
    lit = pts[in.(pts.source, Ref(LIT_FIG1)), :]
    check(nrow(rho) == 22 && nrow(lit) == 49, "Fig. 1 of v03: the 22 densities of this work and the 49 of the literature, as Fig. 1 of v02")
    visc = read_runs(joinpath(DATA, "raw-visc-data.csv"))
    epts = readdata("es_points.csv")
    ecur = readdata("es_curves.csv")
    check_inputs(visc, epts, ecur; mixtures = MIXTURES_MS)
    fig = figure(figsize = (TWO_COLUMNS, 2.75))
    ax1 = fig.add_subplot(1, 3, 1)
    ax2 = fig.add_subplot(1, 3, 2)
    ax3 = fig.add_subplot(1, 3, 3, sharey = ax2)
    density_panel!(ax1, rho, cur, lit)
    panel_title!(ax1, "(a) density, 0.1 MPa")
    for (ax, mix, tag) in ((ax2, "1:1", "(b)"), (ax3, "1:2", "(c)"))
        viscosity_panel!(ax, mix, ecur, visc; labels = false, ms = 3.6, panel = "$tag viscosity, LM:CA $mix")
        ax.set_ylim(3.7, 25)
        panel_title!(ax, "$tag viscosity, LM:CA $mix")
        h, lab = legend_items(mix; ms = 3.6)
        mix == "1:1" || ((h, lab) = (h[end-1:end], lab[end-1:end]))
        ax.legend(h, lab, loc = "upper right", handlelength = 2.0, labelspacing = 0.3)
    end
    ax2.set_ylabel(L"$\eta$ (mPa s)")
    plt.setp(ax3.get_yticklabels(), visible = false)
    fig.tight_layout(w_pad = 1.2)
    save_figure(fig, "fig_data")
end

# ------------------------------------------------------------------------------------------------ Fig. 3: C_p slope by class
const CLASS_LETTERS = ["A", "B", "C", "D", "E"]
slope_ls(T, y) = (k = findall(t -> 293.0 <= t <= 333.2, T); t = T[k]; v = y[k]; tm = sum(t) / length(t);
                  sum((t .- tm) .* (v .- sum(v) / length(v))) / sum(abs2, t .- tm))


"""Fig. 3a, b: C_p,m of one set against temperature (lines: 1:1 solid, 1:2 dashed) with the data of Bergua et al., from
cp_curves.csv of the saft folder (saft/tools/cp_curves.jl)."""
function cp_curve_panel!(ax, cur, set, tag; color)
    for mix in MIXTURES_MS
        c = sort(cur[(cur.set .== set) .& (cur.LMCA .== mix), :], :T_K)
        ax.plot(c.T_K, c.Cp_model_J_mol_K, color = color, ls = mix == "1:1" ? "-" : (0, (4, 2)), lw = 1.2, zorder = 3)
        record!(tag, "set $set, LM:CA $mix (c_p,res of SAFT-VR Mie + ideal gas of Joback's method)", "T (K)" => c.T_K,
                "C_p,m (J mol⁻¹ K⁻¹)" => c.Cp_model_J_mol_K)
        ax.plot(c.T_K, c.Cp_exp_J_mol_K, ls = "none", marker = MARK[mix], ms = 3.8, mfc = LITCOLOR["Bergua 2022"], mec = "white",
                mew = 0.4, zorder = 4)
        record!(tag, "Bergua et al. (2022), LM:CA $mix", "T (K)" => c.T_K, "C_p,m (J mol⁻¹ K⁻¹)" => c.Cp_exp_J_mol_K)
    end
    ax.set_xlim(288, 341)
    ax.set_ylim(305, 382)
    ax.set_xlabel(L"$T$ (K)")
    panel_title!(ax, tag)
    clean!(ax)
end

function fig_cp_slope()
    sev = readdata("scan_eval.csv")
    el = sev[sev.eligible .== true, :]
    check(nrow(el) == 1050, "Fig. 3 of v03: the 1,050 eligible sets of the scan")
    cand = readdata("candidates.csv")
    props = readdata("candidates_props.csv")
    typ = readdata("typical_sets.csv")
    trow = only(eachrow(typ[typ.name .== T_SET, :]))
    cur = readdata("cp_curves.csv")
    meas = Dict(mix => slope_ls(props[(props.name .== "bin_" * SETS[1]) .& (props.LMCA .== mix), :T_K],
                                 props[(props.name .== "bin_" * SETS[1]) .& (props.LMCA .== mix), :Cp_exp_J_mol_K]) for mix in MIXTURES_MS)
    check(abs(meas["1:1"] - 0.7392) < 1e-3 && abs(meas["1:2"] - 0.5065) < 1e-3,
          @sprintf("measured slopes %.4f (1:1) and %.4f (1:2) J/mol/K2, as in the header of candidates.csv", meas["1:1"], meas["1:2"]))
    # the curves of panels (a, b): the slopes of set T and set B and the data, as in typical_sets.csv, candidates.csv and
    # candidates_props.csv
    for mix in MIXTURES_MS
        col = Symbol("dCpdT_" * replace(mix, ":" => "_"))
        ct = sort(cur[(cur.set .== "T") .& (cur.LMCA .== mix), :], :T_K)
        cb = sort(cur[(cur.set .== "B") .& (cur.LMCA .== mix), :], :T_K)
        pb = sort(props[(props.name .== "bin_B") .& (props.LMCA .== mix), :], :T_K)
        st, sb = slope_ls(ct.T_K, ct.Cp_model_J_mol_K), slope_ls(cb.T_K, cb.Cp_model_J_mol_K)
        check(abs(st - trow[col]) < 1e-4 && abs(sb - only(cand[cand.name .== "bin_B", col])) < 1e-4 &&
              ct.Cp_exp_J_mol_K == pb.Cp_exp_J_mol_K && maximum(abs.(cb.Cp_model_J_mol_K ./ pb.Cp_model_J_mol_K .- 1)) < 1e-4,
              @sprintf("Fig. 3a, b, LM:CA %s: slope of set T %+.4f and of set B %+.4f J/mol/K2 (measured %+.4f), as stored", mix, st, sb, meas[mix]))
    end
    rng = MersenneTwister(3)                       # the same jitter at every run
    jit = 0.28 .* (rand(rng, nrow(el)) .- 0.5)
    fig, axes = subplots(2, 2, figsize = (TWO_COLUMNS, 5.3), sharey = "row")
    cp_curve_panel!(axes[1, 1], cur, "T", "(a) set T"; color = INK2)
    cp_curve_panel!(axes[1, 2], cur, "B", "(b) set B, class B"; color = COLOR["B"])
    axes[1, 1].set_ylabel(L"$C_{p,\mathrm{m}}$ (J mol$^{-1}$ K$^{-1}$)")
    h0 = Any[handle_marker(MARK[m]; ms = 3.8, mfc = LITCOLOR["Bergua 2022"], mec = "white", mew = 0.4) for m in MIXTURES_MS]
    append!(h0, [handle_line(color = INK2, lw = 1.2, ls = "-"), handle_line(color = INK2, lw = 1.2, ls = (0, (4, 2)))])
    axes[1, 1].legend(h0, ["data, LM:CA 1:1", "data, LM:CA 1:2", "model, LM:CA 1:1", "model, LM:CA 1:2"], loc = "lower right",
                      handlelength = 2.2, labelspacing = 0.3)
    for (k, mix) in enumerate(MIXTURES_MS)
        ax = axes[2, k]
        tag = "($('c' + k - 1)) LM:CA $mix"
        col = Symbol("dCpdT_" * replace(mix, ":" => "_"))
        for c in 1:5
            i = findall(el.X_class .== c)
            isempty(i) && continue
            ax.plot(c .+ jit[i], el[i, col], ls = "none", marker = "o", ms = 2.2, mfc = MUTED, mec = "none", alpha = 0.45, zorder = 2)
            record!(tag, "eligible sets of the scan, class $(CLASS_LETTERS[c])", "class" => fill(CLASS_LETTERS[c], length(i)),
                    "dC_p,m/dT (J mol⁻¹ K⁻²)" => el[i, col])
        end
        for n in SETS
            r = only(eachrow(cand[cand.name .== "bin_" * n, :]))
            ax.plot([r.class], [r[col]], ls = "none", marker = endswith(n, "2") ? "D" : "*", ms = endswith(n, "2") ? 5.5 : 9,
                    mfc = COLOR[n], mec = INK, mew = 0.6, zorder = 5)
        end
        record!(tag, "parameter sets", "set" => SETS, "class" => [CLASS_LETTERS[only(cand[cand.name .== "bin_" * n, :class])] for n in SETS],
                "dC_p,m/dT (J mol⁻¹ K⁻²)" => [only(cand[cand.name .== "bin_" * n, col]) for n in SETS])
        ax.plot([trow.X_class + 0.3], [trow[col]], ls = "none", marker = "s", ms = 4.5, mfc = "white", mec = INK, mew = 1.0, zorder = 5)
        record!(tag, "set T (association parameters typical of alcohols for LM)", "class" => [CLASS_LETTERS[trow.X_class]],
                "dC_p,m/dT (J mol⁻¹ K⁻²)" => [trow[col]])
        ax.axhline(meas[mix], color = INK, lw = 0.9, ls = (0, (4, 2)), zorder = 3)
        record!(tag, "measured slope (Bergua et al.)", "dC_p,m/dT (J mol⁻¹ K⁻²)" => [meas[mix]])
        ax.axhline(0, color = AXIS, lw = 0.6, zorder = 1)
        for c in 1:5
            n = count(==(c), el.X_class)
            ax.text(c, -3.55, "n = $n", ha = "center", va = "bottom", fontsize = 6.5, color = TEXT)
        end
        ax.set_xticks(1:5)
        ax.set_xticklabels(["$(l)" for l in CLASS_LETTERS])
        ax.set_xlim(0.4, 5.6)
        ax.set_ylim(-3.6, 1.6)
        ax.set_xlabel("class of association")
        panel_title!(ax, tag)
        clean!(ax)
        ax.grid(false, axis = "x")
    end
    axes[2, 1].set_ylabel(L"$\mathrm{d}C_{p,\mathrm{m}}/\mathrm{d}T$ (J mol$^{-1}$ K$^{-2}$)")
    h = Any[handle_marker("o"; ms = 3, mfc = MUTED, mec = "none")]
    lab = ["eligible sets of the scan"]
    for n in SETS
        push!(h, handle_marker(endswith(n, "2") ? "D" : "*"; ms = endswith(n, "2") ? 5.5 : 9, mfc = COLOR[n], mec = INK, mew = 0.6))
        push!(lab, n)
    end
    push!(h, handle_marker("s"; ms = 4.5, mfc = "white", mec = INK, mew = 1.0))
    push!(lab, "T")
    push!(h, handle_line(color = INK, lw = 0.9, ls = (0, (4, 2))))
    push!(lab, "measured")
    fig.legend(h, lab, loc = "lower center", ncol = length(lab), bbox_to_anchor = (0.5, 0.0), handlelength = 2.0, columnspacing = 1.3)
    fig.tight_layout(rect = (0, 0.045, 1, 1), h_pad = 1.6)
    save_figure(fig, "fig_cp_slope")
end

# ------------------------------------------------------------------------------------------------ Fig. 4: the effect of pressure
function fig_effect(; T0 = 313.15)
    pt = readdata("pressure_terms.csv")
    fig, axes = subplots(2, 2, figsize = (TWO_COLUMNS, 5.0), sharey = true)
    for (k, mix) in enumerate(MIXTURES_MS)
        # (a, b): against temperature, as fig_pressure_effect
        ax = axes[1, k]
        tag = "($('a' + k - 1)) LM:CA $mix"
        for n in SETS
            r = pt[(pt.candidate .== n) .& (pt.mixture .== mix), :]
            ax.plot(r.T_K, r.effect_model_pct, color = COLOR[n], ls = DASH[n], lw = 1.1, zorder = 3)
            record!(tag, "entropy scaling, set $n", "T (K)" => r.T_K, "Δ_p (%)" => r.effect_model_pct)
        end
        r = pt[(pt.candidate .== SETS[1]) .& (pt.mixture .== mix), :]
        ax.plot(r.T_K, r.effect_ES_cal_pct, color = INK, ls = (0, (1.5, 1.5)), lw = 1.1, zorder = 4)
        record!(tag, "entropy scaling with the calorimetric c_p,res (V_m, α_p and κ_T of set $(SETS[1]))", "T (K)" => r.T_K,
                "Δ_p (%)" => r.effect_ES_cal_pct)
        ax.errorbar(r.T_K, r.effect_data_pct, yerr = r.effect_data_pct .* (U_P_MPA / (DP / 1e6)), ls = "none", marker = MARK[mix],
                    ms = 4.2, mfc = INK, mec = INK, ecolor = INK, elinewidth = 0.6, capsize = 1.5, zorder = 5)
        record!(tag, "data (bars: standard uncertainty u from the measured pressure)", "T (K)" => r.T_K, "Δ_p (%)" => r.effect_data_pct,
                "u(Δ_p) (%)" => r.effect_data_pct .* (U_P_MPA / (DP / 1e6)))
        panel_title!(ax, tag)
        ax.set_xlabel(L"$T$ (K)")
        ax.set_ylim(0, 14)
        clean!(ax)
        # (c, d): against c_p,res at T0, as fig_effect_vs_cpres
        ax = axes[2, k]
        rb = only(eachrow(pt[(pt.candidate .== SETS[1]) .& (pt.mixture .== mix) .& (abs.(pt.T_K .- T0) .< 1e-6), :]))
        V, a, kT = rb.V_m3_mol, rb.alpha_p_1_K, rb.kappa_T_1_Pa
        LT = rb.dlneta_dT_data_1_K + 2 / 3 * a - 1 / (2 * T0)
        effect(c) = 100 * expm1((2 / 3 * kT - LT * T0 * (V * a - RGAS * kT) / (c + RGAS - RGAS * T0 * a)) * DP)
        check(abs(effect(rb.cp_res_cal_J_mol_K) - rb.effect_ES_cal_pct) < 1e-6 && abs(effect(rb.cp_res_required_J_mol_K) - rb.effect_data_pct) < 1e-3,
              "$mix: the relation of panels (c, d) gives the calorimetric and the required points")
        tag = @sprintf("(%s) LM:CA %s, %.2f K", 'c' + k - 1, mix, T0)
        cs = collect(40.0:2.0:300.0)
        ax.plot(cs, effect.(cs), color = INK2, lw = 0.9, zorder = 2)
        record!(tag, "entropy scaling (line; V_m, α_p and κ_T of set $(SETS[1]), measured temperature derivative)",
                "c_p,res (J mol⁻¹ K⁻¹)" => cs, "Δ_p (%)" => effect.(cs))
        ax.axhline(rb.effect_data_pct, color = INK, lw = 0.8, ls = (0, (4, 2)), zorder = 2)
        record!(tag, "measured effect (dashed line)", "Δ_p (%)" => [rb.effect_data_pct])
        rs = [only(eachrow(pt[(pt.candidate .== n) .& (pt.mixture .== mix) .& (abs.(pt.T_K .- T0) .< 1e-6), :])) for n in SETS]
        for (n, rr) in zip(SETS, rs)
            ax.plot([rr.cp_res_J_mol_K], [rr.effect_model_pct], ls = "none", marker = "o", ms = 5, mfc = COLOR[n], mec = "white",
                    mew = 0.7, zorder = 4)
        end
        record!(tag, "parameter sets (circles)", "set" => SETS, "c_p,res (J mol⁻¹ K⁻¹)" => [rr.cp_res_J_mol_K for rr in rs],
                "Δ_p (%)" => [rr.effect_model_pct for rr in rs])
        ax.plot([rb.cp_res_cal_J_mol_K], [rb.effect_ES_cal_pct], ls = "none", marker = "D", ms = 4.5, mfc = "white", mec = INK,
                mew = 1.0, zorder = 5)
        record!(tag, "calorimetric c_p,res (diamond)", "c_p,res (J mol⁻¹ K⁻¹)" => [rb.cp_res_cal_J_mol_K], "Δ_p (%)" => [rb.effect_ES_cal_pct])
        ax.plot([rb.cp_res_required_J_mol_K], [rb.effect_data_pct], ls = "none", marker = "*", ms = 7.5, color = INK, zorder = 5)
        record!(tag, "c_p,res required by the measured effect (star)", "c_p,res (J mol⁻¹ K⁻¹)" => [rb.cp_res_required_J_mol_K],
                "Δ_p (%)" => [rb.effect_data_pct])
        panel_title!(ax, tag)
        ax.set_xlabel(L"$c_{p,\mathrm{res}}$ (J mol$^{-1}$ K$^{-1}$)")
        ax.set_xlim(40, 300)
        ax.set_ylim(0, 14)
        clean!(ax)
    end
    for i in 1:2
        axes[i, 1].set_ylabel(EFFECT_LABEL)
    end
    h1 = Any[handle_line(color = COLOR[n], ls = DASH[n], lw = 1.1) for n in SETS]
    push!(h1, handle_line(color = INK, ls = (0, (1.5, 1.5)), lw = 1.1), handle_marker("o"; ms = 4.2, mfc = INK, mec = INK))
    l1 = vcat(SETS, [L"calorimetric $c_{p,\mathrm{res}}$", "data"])
    h2 = Any[handle_marker("o"; ms = 5, mfc = COLOR[n], mec = "white") for n in SETS]
    push!(h2, handle_line(color = INK2, lw = 0.9), handle_marker("D"; ms = 4.5, mfc = "white", mec = INK, mew = 1.0),
          handle_line(color = INK, lw = 0.8, ls = (0, (4, 2))), handle_marker("*"; ms = 7.5, color = INK))
    l2 = vcat(SETS, ["entropy scaling", "calorimetric", "data", "required"])
    fig.tight_layout(rect = (0, 0.05, 1, 1), h_pad = 3.2)
    p1 = axes[1, 1].get_position()
    p2 = axes[2, 1].get_position()
    fig.legend(h1, l1, loc = "center", ncol = length(l1), bbox_to_anchor = (0.5, (p1.y0 + p2.y1) / 2 - 0.035), handlelength = 2.2,
               columnspacing = 1.3)
    fig.legend(h2, l2, loc = "lower center", ncol = length(l2), bbox_to_anchor = (0.5, 0.0), handlelength = 2.0, columnspacing = 1.2)
    save_figure(fig, "fig_effect")
end

if abspath(PROGRAM_FILE) == @__FILE__
    open_log("fig_v03")
    setup_style()
    fig_data()
    fig_cp_slope()
    fig_effect()
    close_log()
end
