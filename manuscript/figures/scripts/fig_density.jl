# fig_density.jl: Fig. 1 of the manuscript, one column. Density of LM:CA 1:1 and 1:2 at 0.1 MPa against temperature:
# this work (open symbols), Bergua et al. (2022) and Verma et al. (2021, DL-menthol) (small filled symbols, the
# literature points at 290-345 K), and SAFT-VR Mie with the first parameter set of the table (lines; the other sets are
# compared in the log of model_density.jl). Deepika et al. (2022) is not used in the
# manuscript (the authors, 19 November 2026).
# Reads data/raw-rho-data.csv, data/saft_density_curves.csv and data/saft_density_points.csv (model_density.jl).
# Writes figures/fig_density.tif (300 dpi) and figures/fig_density.pdf.
#
# Run from figures/:  julia --project=../../entropy_scaling/julia_env scripts/fig_density.jl

isdefined(Main, :FIGDIR) || include(joinpath(@__DIR__, "common.jl"))
isdefined(Main, :SLOTS) || include(joinpath(@__DIR__, "figstyle.jl"))

const LIT_FIG1 = ["Bergua 2022", "Verma 2021"]
const LIT_LABEL = Dict("Bergua 2022" => "Bergua et al. (2022)", "Verma 2021" => "Verma et al. (2021), DL-menthol")
const MS_OURS = Dict("1:1" => 4.2, "1:2" => 5.0)   # open symbols of this work, larger than the literature dots
const T_LINE = (290.0, 345.0)                      # SAFT-VR Mie over the temperatures of the plotted points

function fig_density()
    rho = read_runs(joinpath(DATA, "raw-rho-data.csv"))
    rho = rho[in.(rho.mixture, Ref(MIXTURES_MS)), :]
    cur = readdata("saft_density_curves.csv")
    pts = readdata("saft_density_points.csv")
    line_set = SETS[1]
    ours = pts[(pts.source .== "this work") .& in.(pts.mixture, Ref(MIXTURES_MS)), :]
    check(nrow(ours) == nrow(rho) == 22, "density: 22 measured points of LM:CA 1:1 and 1:2")
    for r in eachrow(ours)                          # the plotted points are those of the laboratory file
        k = findfirst((rho.mixture .== r.mixture) .& (tkey.(rho.T_K) .== tkey(r.T_K)))
        k === nothing && error("point not found")
        @assert rho.value[k] == r.rho_exp_kg_m3
    end
    lit = pts[in.(pts.source, Ref(LIT_FIG1)), :]
    check(nrow(lit) == 49 && all(in.(lit.mixture, Ref(MIXTURES_MS))) && all(290 .<= lit.T_K .<= 345),
          "literature: $(nrow(lit)) densities of Bergua (1:1, 1:2) and Verma (1:1) at 290-345 K")
    dev = Symbol("dev_$(line_set)_pct")
    for s in LIT_FIG1, mix in MIXTURES_MS
        d = lit[(lit.source .== s) .& (lit.mixture .== mix), :]
        nrow(d) == 0 && continue
        say(@sprintf("%s, %s: %d points, deviation from set %s %.3f to %.3f %%", s, mix, nrow(d), line_set,
                     minimum(d[!, dev]), maximum(d[!, dev])))
    end

    fig, ax = subplots(figsize = (ONE_COLUMN, 2.9))
    for mix in MIXTURES_MS
        c = cur[(cur.set .== line_set) .& (cur.mixture .== mix) .& (T_LINE[1] .<= cur.T_K .<= T_LINE[2]), :]
        ax.plot(c.T_K, c.rho_kg_m3, color = INK2, lw = 0.9, zorder = 2)
        record!("", "SAFT-VR Mie, set $line_set, LM:CA $mix", "T (K)" => c.T_K, "ρ (kg m⁻³)" => c.rho_kg_m3)
        d = rho[rho.mixture .== mix, :]
        ax.plot(d.T_K, d.value, ls = "none", marker = MARK[mix], ms = MS_OURS[mix], mfc = "none", mec = INK, mew = 0.8,
                zorder = 3)
        record!("", "this work, LM:CA $mix", "T (K)" => d.T_K, "ρ (kg m⁻³)" => d.value)
    end
    for s in LIT_FIG1, mix in MIXTURES_MS
        d = lit[(lit.source .== s) .& (lit.mixture .== mix), :]
        nrow(d) == 0 && continue
        ax.plot(d.T_K, d.rho_exp_kg_m3, ls = "none", marker = MARK[mix], ms = 3.0, mfc = LITCOLOR[s], mec = "white",
                mew = 0.4, zorder = 4)
        record!("", "$(LIT_LABEL[s]), LM:CA $mix", "T (K)" => d.T_K, "ρ (kg m⁻³)" => d.rho_exp_kg_m3)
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
        push!(lab, LIT_LABEL[s])
    end
    push!(h, handle_line(color = INK2, lw = 0.9))
    push!(lab, "SAFT-VR Mie")
    ax.legend(h, lab, loc = "lower left", handlelength = 2.2)
    fig.tight_layout()
    save_figure(fig, "fig_density")
end

if abspath(PROGRAM_FILE) == @__FILE__
    open_log("fig_density")
    setup_style()
    fig_density()
    close_log()
end
