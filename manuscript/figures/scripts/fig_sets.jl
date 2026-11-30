# fig_sets.jl: properties of the four SAFT-VR Mie parameter sets (Section S5 of the Supporting Information).
#   fig_kappa_cp:     (a, b) relative deviation of kappa_T from the values derived from the data of Bergua et al. (2022),
#                     with the band of the selection criterion (1 % at every point, Section 3.2 of the manuscript);
#                     (c, d) molar isobaric heat capacity of the sets (residual part of SAFT-VR Mie plus the ideal-gas
#                     part of Joback's method) and the data of Bergua et al. LM:CA 1:1 in (a) and (c), 1:2 in (b) and
#                     (d). Two columns.
#   fig_assoc_share:  share of the association term in the stiffness V_m/(R T kappa_T) against its share in the
#                     residual Helmholtz energy, LM:CA 1:1 at 0.1 MPa and 298.15 K: the eligible density-equivalent
#                     points of the scan (within Phi_rho,ref) and the four sets; (a) the whole range, (b) near the
#                     origin. Two columns.
# Reads data/candidates.csv, data/candidates_props.csv, data/scan_eval.csv, data/terms_candidates.csv and
# data/terms_scan.csv. Writes figures/fig_kappa_cp and figures/fig_assoc_share (.tif, 300 dpi, and .pdf).
#
# Run from figures/:  julia --project=../../entropy_scaling/julia_env scripts/fig_sets.jl

isdefined(Main, :FIGDIR) || include(joinpath(@__DIR__, "common.jl"))
isdefined(Main, :SLOTS) || include(joinpath(@__DIR__, "figstyle.jl"))

const KT_CRITERION = 1.0                  # %, at every point of Bergua et al. (the rule that keeps a set)
const CRITERION_BAND = "#e8e7e2"          # light neutral band behind the curves
const SCAN_DOT = "#8a8984"                # the scan points: neutral grey, apart from every set colour
const T_TERMS = 298.15                    # temperature of the contributions of the terms (LM:CA 1:1, 0.1 MPa)
const mpatches = pyimport("matplotlib.patches")
# label offsets (points) of the sets in the panels of fig_assoc_share (set by eye; default (5, 5))
const SHARE_LABEL_OFFSET = Dict(("(a)", "D") => (-4, 7), ("(a)", "E") => (-4, 7), ("(b)", "B") => (6, -3),
                                ("(b)", "A2") => (6, 3))

function fig_kappa_cp()
    props = readdata("candidates_props.csv")
    cand = readdata("candidates.csv")
    fig, axes = subplots(2, 2, figsize = (TWO_COLUMNS, 4.9), sharex = true)
    for (k, mix) in enumerate(MIXTURES_MS)
        key = replace(mix, ":" => "_")
        axk, axc = axes[1, k], axes[2, k]
        axk.axhspan(-KT_CRITERION, KT_CRITERION, color = CRITERION_BAND, lw = 0, zorder = 1)
        axk.axhline(0, color = AXIS, lw = 0.7, zorder = 2)
        cp_data = nothing
        for n in SETS
            p = sort(props[(props.name .== "bin_$n") .& (props.LMCA .== mix), :], :T_K)
            c = only(eachrow(cand[cand.name .== "bin_$n", :]))
            rd = 100 .* (p.kappaT_model_1_GPa ./ p.kappaT_exp_1_GPa .- 1)
            rdcp = 100 .* (p.Cp_model_J_mol_K ./ p.Cp_exp_J_mol_K .- 1)
            npts = mix == "1:1" ? 20 : 18
            # the curves reproduce the deviations stored by the choice of the sets (candidates.csv)
            ok = nrow(p) == npts && abs(minimum(rd) - c[Symbol("RDkT_min_$key")]) < 1e-3 &&
                 abs(maximum(rd) - c[Symbol("RDkT_max_$key")]) < 1e-3 &&
                 abs(sum(rdcp) / npts - c[Symbol("RDCp_mean_$key")]) < 5e-3
            check(ok && maximum(abs.(rd)) < KT_CRITERION,
                  @sprintf("set %s, LM:CA %s: %d points; kappa_T %.2f to %.2f %% (within %.0f %%), C_p,m %.1f %% on average, as in candidates.csv",
                           n, mix, nrow(p), minimum(rd), maximum(rd), KT_CRITERION, sum(rdcp) / npts))
            cp_data === nothing ? (cp_data = p[:, [:T_K, :Cp_exp_J_mol_K]]) :
                check(cp_data == p[:, [:T_K, :Cp_exp_J_mol_K]], "set $n, LM:CA $mix: the same data of Bergua et al.")
            axk.plot(p.T_K, rd, color = COLOR[n], ls = DASH[n], lw = 1.1, zorder = 3)
            record!("($('a' + k - 1)) LM:CA $mix", "set $n", "T (K)" => p.T_K, "RD of κ_T (%)" => rd)
            axc.plot(p.T_K, p.Cp_model_J_mol_K, color = COLOR[n], ls = DASH[n], lw = 1.1, zorder = 3)
            record!("($('c' + k - 1)) LM:CA $mix", "set $n", "T (K)" => p.T_K, "C_p,m (J mol⁻¹ K⁻¹)" => p.Cp_model_J_mol_K)
        end
        axc.plot(cp_data.T_K, cp_data.Cp_exp_J_mol_K, ls = "none", marker = MARK[mix], ms = 3.8,
                 mfc = LITCOLOR["Bergua 2022"], mec = "white", mew = 0.4, zorder = 4)
        record!("($('c' + k - 1)) LM:CA $mix", "Bergua et al. (2022)", "T (K)" => cp_data.T_K,
                "C_p,m (J mol⁻¹ K⁻¹)" => cp_data.Cp_exp_J_mol_K)
        axk.set_ylim(-1.5, 1.5)
        axc.set_ylim(315, 380)
        axk.set_xlim(288, 341)
        axc.set_xlabel(L"$T$ (K)")
        panel_title!(axk, "($('a' + k - 1)) LM:CA $mix")
        panel_title!(axc, "($('c' + k - 1)) LM:CA $mix")
        clean!(axk)
        clean!(axc)
    end
    axes[1, 1].set_ylabel(L"Relative deviation of $\kappa_T$ (%)")
    axes[2, 1].set_ylabel(L"$C_{p,\mathrm{m}}$ (J mol$^{-1}$ K$^{-1}$)")
    h = Any[handle_line(color = COLOR[n], ls = DASH[n], lw = 1.1) for n in SETS]
    lab = copy(SETS)
    push!(h, mpatches.Patch(facecolor = CRITERION_BAND, edgecolor = "none"))
    push!(lab, L"$\kappa_T$ within 1%")
    for mix in MIXTURES_MS
        push!(h, handle_marker(MARK[mix]; ms = 3.8, mfc = LITCOLOR["Bergua 2022"], mec = "white", mew = 0.4))
        push!(lab, "Bergua et al. (2022), $mix")
    end
    fig.legend(h, lab, loc = "lower center", ncol = length(h), bbox_to_anchor = (0.5, 0.0), handlelength = 2.2,
               columnspacing = 1.2)
    fig.tight_layout(rect = (0, 0.05, 1, 1), h_pad = 1.2, w_pad = 2.0)
    save_figure(fig, "fig_kappa_cp")
end

"Share (%) of the association term in the residual Helmholtz energy and in the stiffness V_m/(R T kappa_T)."
share_a(a) = 100 * a["assoc"] / sum(a[t] for t in ("hs", "disp", "chain", "assoc"))
share_k(K) = 100 * abs(K["assoc"]) / (1 + sum(K[t] for t in ("hs", "disp", "chain", "assoc")))

function fig_assoc_share()
    ts = readdata("terms_scan.csv")
    ev = readdata("scan_eval.csv")
    tc = readdata("terms_candidates.csv")
    sc = ts[ts.source .== "scan", :]
    el = ev[string.(ev.eligible) .== "true", :]
    check(nrow(sc) == nrow(el) && Set(sc.start) == Set(el.start),
          "terms_scan.csv holds the $(nrow(sc)) eligible density-equivalent points of the scan ($(nrow(el)) in scan_eval.csv)")
    terms = ("hs", "disp", "chain", "assoc")
    xa = [share_a(Dict(t => r[Symbol("a_$t")] for t in terms)) for r in eachrow(sc)]
    yk = [share_k(Dict(t => r[Symbol("K_$t")] for t in terms)) for r in eachrow(sc)]
    say(@sprintf("scan: association in a_res %.2f to %.1f %%, in the stiffness at most %.1f %%", minimum(xa),
                 maximum(xa), maximum(yk)))
    pts = Dict{String,Tuple{Float64,Float64}}()
    for n in SETS
        rows = tc[(tc.set .== n) .& (abs.(tc.T_K .- T_TERMS) .< 1e-6), :]
        a = Dict(r.term => r.a for r in eachrow(rows))
        K = Dict(r.term => r.K for r in eachrow(rows))
        ok = abs(sum(a[t] for t in terms) - a["sum"]) < 1e-5 && abs(sum(K[t] for t in terms) - K["sum"]) < 1e-4
        pts[n] = (share_a(a), share_k(K))
        check(ok, @sprintf("set %s at %.2f K: the terms add up to the model; association %.2f %% of a_res, %.2f %% of the stiffness",
                           n, T_TERMS, pts[n]...))
    end

    # (a) the whole range, with equal scales; (b) near the origin
    fig, axes = subplots(1, 2, figsize = (TWO_COLUMNS, 3.3))
    for (ax, lim, ticks, tag) in ((axes[1], 80.0, 0:20:80, "(a)"), (axes[2], 0.8, 0:0.2:0.8, "(b)"))
        ax.plot([0, lim], [0, lim], color = AXIS, lw = 0.8, ls = (0, (3, 2)), zorder = 2)
        ax.text(0.62 * lim, 0.62 * lim + 0.03 * lim, "equal shares", rotation = 45, rotation_mode = "anchor",
                ha = "center", va = "bottom", fontsize = 7, color = TEXT)
        inside = (xa .<= lim) .& (yk .<= lim)
        ax.scatter(xa[inside], yk[inside], s = 5, color = SCAN_DOT, alpha = 0.6, linewidths = 0, zorder = 3)
        xq, yq = "association in a_res (%)", "association in V_m/(RTκ_T) (%)"
        record!(tag, "eligible density-equivalent sets of the scan (within the axes)", xq => xa[inside], yq => yk[inside])
        shown = [n for n in SETS if pts[n][1] <= lim && pts[n][2] <= lim]
        record!(tag, "parameter sets", "set" => shown, xq => [pts[n][1] for n in shown], yq => [pts[n][2] for n in shown])
        for n in SETS
            x, y = pts[n]
            (x <= lim && y <= lim) || continue
            second = endswith(n, "2")
            ax.scatter([x], [y], marker = second ? "D" : "*", s = second ? 30 : 85, c = COLOR[n], edgecolors = INK,
                       linewidths = 0.6, zorder = second ? 5 : 4, clip_on = false)
            # sets close to the origin of (a) are labelled in (b)
            lim > 10 && max(x, y) < 0.02 * lim && continue
            ax.annotate(n, (x, y), xytext = get(SHARE_LABEL_OFFSET, (tag, n), (5, 5)), textcoords = "offset points",
                        fontsize = 7.5, fontweight = "bold", color = TEXT, zorder = 6)
        end
        ax.set_xlim(0, lim)
        ax.set_ylim(0, lim)
        ax.set_aspect("equal")
        ax.set_xticks(ticks)
        ax.set_yticks(ticks)
        ax.set_xlabel(L"Association in $a_\mathrm{res}$ (%)")
        ax.set_ylabel(L"Association in $V_\mathrm{m}/(RT\kappa_T)$ (%)")
        panel_title!(ax, tag)
        clean!(ax)
        say(@sprintf("%s: %d of the %d scan points within 0-%g %%", tag, count(inside), length(xa), lim))
    end
    h = Any[handle_marker("o"; ms = 3, mfc = SCAN_DOT, mec = "none")]
    lab = ["eligible sets of the scan"]
    for n in SETS
        second = endswith(n, "2")
        push!(h, handle_marker(second ? "D" : "*"; ms = second ? 4.5 : 7, mfc = COLOR[n], mec = INK, mew = 0.6))
        push!(lab, n)
    end
    axes[1].legend(h, lab, loc = "upper left", handlelength = 1.2, labelspacing = 0.35)
    fig.tight_layout(w_pad = 3.0)
    save_figure(fig, "fig_assoc_share")
end

if abspath(PROGRAM_FILE) == @__FILE__
    open_log("fig_sets")
    setup_style()
    fig_kappa_cp()
    fig_assoc_share()
    close_log()
end
