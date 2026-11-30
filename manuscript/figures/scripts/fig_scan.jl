# fig_scan.jl: the density-equivalent SAFT-VR Mie parameter sets of the scan, and the choice by kappa_T.
#   (a) plane of the segment numbers of LM and CA; (b) plane of the association energies (logarithmic axes).
# Points: the eligible density-equivalent points of the scan (objective S <= S_ref; sigma, epsilon and lambda_r not at
# a bound; one liquid phase), coloured by the mean relative deviation of kappa_T from Bergua et al. (2022) (mean of
# 1:1 and 1:2; colour scale clipped at +-40 %). Stars: the parameter sets within S_ref; diamonds: the sets within the
# second density tolerance only (not among the points). Reads data/scan_eval.csv and data/candidates.csv. Two columns.
#
# Run from figures/:  julia --project=../../entropy_scaling/julia_env scripts/fig_scan.jl

isdefined(Main, :FIGDIR) || include(joinpath(@__DIR__, "common.jl"))
isdefined(Main, :SLOTS) || include(joinpath(@__DIR__, "figstyle.jl"))

const DIVERGING = ["#104281", "#3987e5", "#9ec5f4", "#f0efec", "#f2a7a6", "#e34948", "#9e2322"]
const CLIP = 40.0
# label offsets (points) of the sets in each panel; sets at the same place share a label
const LABEL_OFFSET = [Dict("A2" => (8, 7), "D" => (14, -1), "E" => (14, -10), "B" => (6, 4)),
                      Dict("D" => (-16, 5), "E" => (6, 5), "B" => (8, -14), "A2" => (6, 4))]   # set by eye; default (6, 4)

function fig_scan()
    scan = readdata("scan_eval.csv")
    cand = readdata("candidates.csv")
    el = scan[string.(scan.eligible) .== "true", :]
    check(nrow(el) > 0, "eligible density-equivalent points within S_ref: $(nrow(el))")
    check(all(el.eq_S_ref .== true), "every plotted point is within S_ref")
    kt = (el.RDkT_mean_1_1 .+ el.RDkT_mean_1_2) ./ 2
    say(@sprintf("mean deviation of kappa_T over the plotted points: %.0f to %+.0f %% (median %.0f %%)", minimum(kt),
                 maximum(kt), sort(kt)[(length(kt) + 1) ÷ 2]))
    order = sortperm(abs.(kt); rev = true)                 # the points closest to the data are drawn last
    cmap = mcolors.LinearSegmentedColormap.from_list("diverging", DIVERGING)
    norm = mcolors.Normalize(-CLIP, CLIP)
    getc(n) = only(eachrow(cand[cand.name .== "bin_$n", :]))

    fig, axes = subplots(1, 2, figsize = (TWO_COLUMNS, 3.1))
    panels = [("m_LM", "m_CA", L"Segment number of LM, $m$", L"Segment number of CA, $m$", false, "(a)"),
              ("epsilon_HB_LM", "epsilon_HB_CA", L"$\varepsilon_\mathrm{HB}/k$ of LM (K)",
               L"$\varepsilon_\mathrm{HB}/k$ of CA (K)", true, "(b)")]
    sc = nothing
    for (k, (xn, yn, xl, yl, logs, tag)) in enumerate(panels)
        ax = axes[k]
        x, y = el[order, xn], el[order, yn]
        c = clamp.(kt[order], -CLIP, CLIP)
        sc = ax.scatter(x, y, c = c, cmap = cmap, norm = norm, s = 6, linewidths = 0.25, edgecolors = "#8a8984",
                        zorder = 2)
        xq, yq = logs ? ("ε_HB/k of LM (K)", "ε_HB/k of CA (K)") : ("m of LM", "m of CA")
        record!(tag, "eligible density-equivalent sets of the scan (color: mean RD of κ_T, scale clipped at ±$(Int(CLIP)) %)",
                xq => x, yq => y, "mean RD of κ_T (%)" => kt[order])
        groups = Vector{Any}()
        for n in SETS
            r = getc(n)
            cx, cy = r[xn], r[yn]
            g = findfirst(g -> abs(g[1] / cx - 1) < 0.01 && abs(g[2] / cy - 1) < 0.01, groups)
            g === nothing ? push!(groups, (cx, cy, [n])) : push!(groups[g][3], n)
            second = r.tolerance == 2
            ax.scatter([cx], [cy], marker = second ? "D" : "*", s = second ? 30 : 85, c = second ? "white" : "none",
                       edgecolors = INK, linewidths = 0.8, zorder = second ? 4 : 3)
        end
        record!(tag, "parameter sets (stars: within Φ_ρ,ref; diamond: within the second tolerance)", "set" => SETS,
                xq => [getc(n)[xn] for n in SETS], yq => [getc(n)[yn] for n in SETS])
        for (gx, gy, names) in groups
            lab = join(names, ", ")
            ax.annotate(lab, (gx, gy), xytext = get(LABEL_OFFSET[k], lab, (6, 4)), textcoords = "offset points",
                        fontsize = 7.5, fontweight = "bold", color = TEXT, zorder = 5)
        end
        if logs
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_xlim(0.6, 1.5e4)
            ax.set_ylim(0.6, 1.5e4)
            ticks = [1, 10, 100, 1000, 10000]
            labels = ["1", "10", L"$10^2$", L"$10^3$", L"$10^4$"]
            ax.set_xticks(ticks)
            ax.set_xticklabels(labels)
            ax.set_yticks(ticks)
            ax.set_yticklabels(labels)
        else
            ax.set_xticks([2, 4, 6, 8, 10])
            ax.set_yticks([2, 4, 6, 8, 10])
        end
        ax.set_xlabel(xl)
        ax.set_ylabel(yl)
        panel_title!(ax, tag)
        clean!(ax)
    end
    fig.subplots_adjust(left = 0.075, right = 0.875, bottom = 0.15, top = 0.92, wspace = 0.28)
    cax = fig.add_axes([0.895, 0.15, 0.013, 0.77])          # colour bar in its own axes, close to panel (b)
    cb = fig.colorbar(sc, cax = cax, extend = "both")
    cb.set_label(L"Mean deviation of $\kappa_T$ from Bergua et al. (%)")
    cb.outline.set_edgecolor(AXIS)
    cb.ax.tick_params(length = 2, width = 0.6, labelsize = 7.5)
    save_figure(fig, "fig_scan")
end

if abspath(PROGRAM_FILE) == @__FILE__
    open_log("fig_scan")
    setup_style()
    fig_scan()
    close_log()
end
