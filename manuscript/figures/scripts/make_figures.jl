# make_figures.jl: draws every manuscript figure in one Julia session (PyPlot loads once), with one log.
# Run prepare_data.jl and model_density.jl first (they write the inputs in data/). Then, from figures/:
#     julia --project=../../entropy_scaling/julia_env scripts/make_figures.jl
# Writes figures/<name>.tif (300 dpi) and figures/<name>.pdf, figure_data/<name>.csv (the series that each figure draws,
# since task 9; the workbook of the Supporting Information is made from them), and logs/make_figures.log.

include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "figstyle.jl"))
for f in ("fig_density.jl", "fig_viscosity.jl", "fig_pressure_effect.jl", "fig_scan.jl", "fig_sets.jl", "fig_es.jl",
          "fig_toc.jl")
    include(joinpath(@__DIR__, f))
end

open_log("make_figures")
setup_style()
fig_density()             # Fig. 1 (mandatory): density of 1:1 and 1:2 with the literature and SAFT-VR Mie
fig_viscosity()           # Fig. 2 (mandatory): viscosity, (a) 1:1, (b) 1:2
fig_scan()                # Fig. 3
fig_pressure_effect()     # Fig. 4
fig_effect_vs_cpres()     # Fig. 5
fig_kappa_cp()            # Fig. S2: kappa_T and C_p,m of the four sets against Bergua et al.
fig_assoc_share()         # Fig. S3: share of association in the stiffness and in a_res (scan and the four sets)
fig_es_deviations()       # Fig. S4: deviations of entropy scaling at 0.1 and 5 MPa
fig_cp_terms()            # Fig. S5: terms of c_p,res at 313.15 K
fig_cp_required()         # Fig. S6: c_p,res of the sets, calorimetric and required by the data
fig_scan_effect()         # Fig. S7: pressure effect predicted across the scan (check of Section 4.5)
fig_toc()                 # TOC graphic (task 8): the structures and the relation of Fig. 5, without numbers
close_log()
