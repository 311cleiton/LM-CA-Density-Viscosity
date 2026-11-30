# fig_viscosity.jl: Fig. 2 of the manuscript, two columns. Viscosity against temperature at 0.1 and 5 MPa, with
# entropy scaling: (a) LM:CA 1:1, (b) LM:CA 1:2. Data at 0.1 MPa (filled) and 5 MPa (open), and the viscosity of the
# parameter sets (eight alphas fitted at 0.1 MPa; 5 MPa predicted).
# Reads data/raw-visc-data.csv, data/es_points.csv and data/es_curves.csv. Logarithmic viscosity axis, so that equal
# relative deviations look equal. Writes figures/fig_viscosity.tif (300 dpi) and figures/fig_viscosity.pdf.
#
# Run from figures/:  julia --project=../../entropy_scaling/julia_env scripts/fig_viscosity.jl

isdefined(Main, :FIGDIR) || include(joinpath(@__DIR__, "common.jl"))
isdefined(Main, :SLOTS) || include(joinpath(@__DIR__, "figstyle.jl"))

const ETA_TICKS = [4, 5, 6, 8, 10, 15, 20]

function viscosity_panel!(ax, mix, cur, visc; labels = true, ms = 4.0, panel = "LM:CA $mix")
    for n in SETS, p in (P_LOW, P_HIGH)
        c = cur[(cur.candidate .== n) .& (cur.mixture .== mix) .& (cur.p_Pa .== p), :]
        ax.plot(c.T_K, c.eta_model_mPa_s, color = COLOR[n], ls = DASH[n], lw = 1.0, zorder = 3)
        record!(panel, "entropy scaling, set $n, " * (p == P_LOW ? "0.1 MPa (fitted)" : "5 MPa (predicted)"),
                "T (K)" => c.T_K, "η (mPa s)" => c.eta_model_mPa_s)
    end
    for (p, filled) in ((P_LOW, true), (P_HIGH, false))
        d = visc[(visc.mixture .== mix) .& (visc.p_Pa .== p), :]
        ax.plot(d.T_K, d.value, ls = "none", marker = MARK[mix], ms = ms, mfc = filled ? INK : "white", mec = INK,
                mew = 0.8, zorder = 5)
        record!(panel, "data, " * (p == P_LOW ? "0.1 MPa" : "5 MPa"), "T (K)" => d.T_K, "η (mPa s)" => d.value)
    end
    if labels    # direct labels of the curves of each pressure: above-right at 5 MPa, below-left at 0.1 MPa
        for (p, T0, off, ha, va, text) in ((P_HIGH, 306.15, (5, 5), "left", "bottom", "5 MPa (predicted)"),
                                           (P_LOW, 314.15, (-5, -5), "right", "top", "0.1 MPa (fitted)"))
            e = cur[(cur.mixture .== mix) .& (cur.p_Pa .== p) .& (abs.(cur.T_K .- T0) .< 1e-6), :eta_model_mPa_s]
            ax.annotate(text, (T0, off[2] > 0 ? maximum(e) : minimum(e)), xytext = off, textcoords = "offset points",
                        ha = ha, va = va, fontsize = 7, color = TEXT)
        end
    end
    ax.set_yscale("log")
    ax.set_yticks(ETA_TICKS)
    ax.set_yticklabels(string.(ETA_TICKS))
    ax.yaxis.set_minor_locator(mticker.NullLocator())
    ax.yaxis.set_minor_formatter(mticker.NullFormatter())
    ax.set_ylim(4, 25)
    ax.set_xlim(290, 336)
    ax.set_xlabel(L"$T$ (K)")
    clean!(ax)
end

function legend_items(mix; ms = 4.0)
    h = [handle_line(color = COLOR[n], ls = DASH[n], lw = 1.0) for n in SETS]
    lab = copy(SETS)
    push!(h, handle_marker(MARK[mix]; ms = ms, mfc = INK, mec = INK, mew = 0.8))
    push!(h, handle_marker(MARK[mix]; ms = ms, mfc = "white", mec = INK, mew = 0.8))
    append!(lab, ["data, 0.1 MPa", "data, 5 MPa"])
    return h, lab
end

function check_inputs(visc, pts, cur; mixtures = MIXTURES_MS)
    # the data of the figure are the points that the entropy-scaling folder fitted and predicted (18 per mixture)
    for n in SETS
        e = pts[(pts.candidate .== n) .& (pts.variant .== "full") .& in.(pts.mixture, Ref(mixtures)), :]
        ok = nrow(e) == 18 * length(mixtures) && all(eachrow(e)) do r
            k = findfirst((visc.mixture .== r.mixture) .& (visc.p_Pa .== r.p_Pa) .& (tkey.(visc.T_K) .== tkey(r.T_K)))
            k !== nothing && visc.value[k] == r.eta_exp_mPa_s
        end
        # the curves pass through the computed viscosity at the measured temperatures
        worst = maximum(eachrow(e)) do r
            c = cur[(cur.candidate .== n) .& (cur.mixture .== r.mixture) .& (cur.p_Pa .== r.p_Pa) .&
                    (abs.(cur.T_K .- r.T_K) .< 1e-6), :eta_model_mPa_s]
            abs(only(c) / r.eta_model_mPa_s - 1)
        end
        check(ok && worst < 1e-8, @sprintf("set %s, LM:CA %s: %d data points as in es_points.csv; curves through the computed viscosities (%.1e)",
                                           n, join(mixtures, " and "), nrow(e), worst))
    end
end

function fig_viscosity()
    visc = read_runs(joinpath(DATA, "raw-visc-data.csv"))
    pts = readdata("es_points.csv")
    cur = readdata("es_curves.csv")
    check_inputs(visc, pts, cur; mixtures = MIXTURES_MS)
    fig, axes = subplots(1, 2, figsize = (TWO_COLUMNS, 2.95), sharey = true)
    for (k, (mix, tag)) in enumerate(zip(MIXTURES_MS, ("(a)", "(b)")))
        ax = axes[k]
        viscosity_panel!(ax, mix, cur, visc; panel = "$tag LM:CA $mix")
        ax.set_ylim(3.7, 25)                        # room below the lowest data point
        k == 1 && ax.set_ylabel(L"$\eta$ (mPa s)")
        panel_title!(ax, "$tag LM:CA $mix")
        h, lab = legend_items(mix)
        k == 1 || ((h, lab) = (h[end-1:end], lab[end-1:end]))   # the sets once, in (a); (b) shows its own symbols
        ax.legend(h, lab, loc = "upper right", handlelength = 2.4, labelspacing = 0.35)
    end
    fig.tight_layout(w_pad = 2.0)
    save_figure(fig, "fig_viscosity")
end

if abspath(PROGRAM_FILE) == @__FILE__
    open_log("fig_viscosity")
    setup_style()
    fig_viscosity()
    close_log()
end
