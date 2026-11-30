# check_set0_stability.jl: stability of the homogeneous liquid of set 0 (the fit without association that defines
# Phi_rho,ref) at each of the 36 viscosity points, for the footnote of Table 4 and Section 4.5 of the manuscript
# (task 6, 24 November 2026). Set B is checked in the same way, for comparison (entropy_scaling/logs).
#
# entropy_scaling/CSV/eos_points.csv records for each set only the lowest tangent-plane distance over the 36 points
# (stability() of entropy_scaling/es_bin_common.jl). This script calls the same function once per point, with the same
# grid of trial compositions and the same tolerance (TPD_TOL), so that the stability at each point can be checked.
# It reads the parameter sets and the viscosity runs of the entropy-scaling folder and writes nothing but its output.
#
# Run from figures/, with the Julia environment of the entropy-scaling folder:
#   julia --project=../../entropy_scaling/julia_env scripts/check_set0_stability.jl > logs/check_set0_stability.log

include(joinpath(@__DIR__, "..", "..", "..", "entropy_scaling", "es_bin_common.jl"))
using Dates

println("================ check_set0_stability.jl: ", Dates.format(now(), "yyyy-mm-ddTHH:MM:SS"), " ================")
runs = load_visc()
npts = sum(length(r.T) for r in runs)
@printf("%d runs, %d points; unstable when the lowest tangent-plane distance is below %.0e, or the liquid boils\n",
        length(runs), npts, TPD_TOL)
for n in ("0", "B")
    m = load_candidate(n)
    nst = 0
    for r in runs, (k, T) in enumerate(r.T)
        st = stability(m, [ViscRun(r.name, r.label, r.x, r.p, [T], [r.eta[k]])])
        nst += st.status == :stable
        @printf("  set %-2s LM:CA %-4s %4.1f MPa %.2f K: %-16s lowest tpd %9.3g at trial x_LM %.4g; sum z phi %.3g\n",
                n, r.label, r.p / 1e6, T, st.status, st.tpd, st.xw, st.pbubble_rel)
    end
    @printf("set %s: liquid stable at %d of %d points\n", n, nst, npts)
end
