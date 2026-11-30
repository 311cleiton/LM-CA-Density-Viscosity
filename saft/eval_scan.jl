# EVALUATION OF THE SCAN (task 2 of reports/2026-11-10-TODO-SAFTVRMie-map-Bergua-2022.md, Sections 4.3 and 4.4): every
# point of a file of fits (PE_bin_scan.jl, or CSV/fits_12param.csv of task 1) with S within the second density
# tolerance is evaluated with bin_eval.jl:
#   - the four eligibility conditions of Section 4.3: sigma, epsilon and lambda_r not at a bound (m, epsilon_HB and K
#     may be, decision 11); S within the density tolerance (S_ref, and the repeatability of the density meter for the second tolerance); the liquid
#     stable at every point of our density (tangent-plane distance on a grid of trial compositions, bin_eval.jl);
#     kappa_T and C_p,res finite at every temperature of Bergua et al.;
#   - the nonbonded fractions in LM:CA 1:1 at 298.15 K and 1 bar, and the class of X of all sites;
#   - the deviations from Bergua et al. (1:1 and 1:2): kappa_T (S_kappa, mean and extreme RD), the speed of sound with
#     the measured C_p,m and with that of the model (Joback), C_p,m with Joback, alpha, and dC_p,m/dT at 293-333 K;
#   - C_p,res at 293.15, 313.15 and 333.15 K for 1:1 and 1:2.
# The vapor pressure is not computed here: it enters neither the eligibility nor the choice (Section 4.5, psat_check.jl).
# If the output file exists, the starts already in it are skipped and the new ones appended (the scan can be
# evaluated while it runs); the summary covers the whole output file.
#
# Run from this folder:
#   julia -t 8 --project=julia_env eval_scan.jl [fits=CSV/scan_fits.csv] [out=CSV/scan_eval.csv]

include(joinpath(@__DIR__, "bin_common.jl"))
include(joinpath(@__DIR__, "bin_eval.jl"))
using Dates

fits_file = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "CSV", "scan_fits.csv")
out       = length(ARGS) >= 2 ? ARGS[2] : joinpath(@__DIR__, "CSV", "scan_eval.csv")

data = load_density()
tmpl = make_template()
B    = load_bergua()
jb   = joback_ideal()
S_ref, S_tol2 = S_tolerances()
TOL2 = round(S_tol2 / S_ref; digits = 2)                    # second tolerance in units of S_ref, for the printout
tab   = read_table(fits_file)
tab   = (tab[1], filter(r -> length(r) == length(tab[1]), tab[2]))   # a line still being written is skipped
start = column(tab, "start"; T = Int)
Sfit  = column(tab, "S")
Z     = hcat([column(tab, n) for n in ZNAMES]...)
sel   = findall(s -> isfinite(s) && s <= S_tol2 * (1 + 1e-9), Sfit)
done  = isfile(out) ? Set(column(read_table(out), "start"; T = Int)) : Set{Int}()
nsel  = length(sel)
sel   = filter(q -> !(start[q] in done), sel)
println(now(), "  ", fits_file, ": ", length(Sfit), " fits, ", nsel, " within the second tolerance (S <= ",
        @sprintf("%.4e", S_tol2), "); ", length(done), " already evaluated, ", length(sel), " to evaluate; threads: ", Threads.nthreads())
flush(stdout)

res = Vector{Any}(undef, length(sel))
t0 = time()
Threads.@threads :dynamic for q in eachindex(sel)
    res[q] = try
        eval_point(tmpl, Z[sel[q], :], data, B, jb, S_ref, S_tol2)
    catch err
        err
    end
end
bad = findall(r -> r isa Exception, res)
@printf("evaluated in %.1f min; %d evaluations failed\n", (time() - t0) / 60, length(bad))
for q in bad[1:min(end, 3)]
    println("  start ", start[sel[q]], ": ", sprint(showerror, res[q])[1:min(end, 200)])
end

mean(v) = sum(v) / length(v)
f4(v) = join([@sprintf("%.4f", x) for x in v], ",")
labs = [replace(b.label, ":" => "_") for b in B]
newfile = !isfile(out)
open(out, newfile ? "w" : "a") do io
    if newfile
        println(io, "# evaluation of ", basename(fits_file), " by eval_scan.jl; S_ref = ", @sprintf("%.6e", S_ref), ", second tolerance ",
                TOL2, " S_ref; Bergua et al. at 0.1 MPa: ", join(["$(b.label) $(length(b.T)) points $(minimum(b.T))-$(maximum(b.T)) K" for b in B], ", "))
        println(io, "# RD = 100 (model/exp - 1); u: with the measured C_p,m; u_cpmodel and Cp: with C_p,res + Joback; dCpdT by least squares at 293-333 K; ",
                "measured dCpdT: ", join([@sprintf("%s %.4f", b.label, slope(b.T, b.Cp)) for b in B], ", "), " J/mol/K2")
        println(io, "start,S,S_over_S_ref,", join(["S_" * replace(replace(d.label, "LM:CA " => ""), ":" => "_") for d in data], ","), ",AARD_pct,eq_S_ref,eq_tol2,",
                "bound_core,bound_all,stable,tpd_min,tpd_T_K,tpd_mixture,tpd_x_LM_trial,pbubble_over_p,eligible,eligible_tol2,X_LM,X_CA,X_all,X_class,S_kappa,rms_lnkT_pct,",
                join(["RDkT_mean_$l,RDkT_min_$l,RDkT_max_$l" for l in labs], ","), ",",
                join(["RDu_mean_$l" for l in labs], ","), ",", join(["RDu_cpmodel_mean_$l" for l in labs], ","), ",",
                join(["RDCp_mean_$l" for l in labs], ","), ",", join(["RDalpha_mean_$l" for l in labs], ","), ",",
                join(["dCpdT_$l" for l in labs], ","), ",", join(["cpres_$(l)_$(T)" for l in labs for T in T_CPRES], ","), ",",
                join(ZNAMES, ","))
    end
    for (q, r) in enumerate(res)
        r isa Exception && continue
        s = sel[q]
        kt = join([@sprintf("%.4f,%.4f,%.4f", mean(v), minimum(v), maximum(v)) for v in r.rdkT], ",")
        @printf(io, "%d,%.6e,%.5f,%s,%.5f,%s,%s,%s,%s,%s,%.4e,%.2f,%s,%.4f,%.4e,%s,%s,%.6f,%.6f,%.6f,%d,%.6e,%.4f,%s,%s,%s,%s,%s,%s,%s,%s\n",
                start[s], r.S, r.S / S_ref, join([@sprintf("%.6e", x) for x in r.Smix], ","), r.AARD, r.eq1, r.eq2,
                r.bound_core, r.bound_all, r.stable, r.stab.tpd, r.stab.T, replace(r.stab.mix, "LM:CA " => ""), r.stab.xw,
                r.stab.pbubble_rel, r.eligible1, r.eligible2, r.XLM, r.XCA, r.Xall, r.Xclass, r.S_kappa,
                100 * sqrt(r.S_kappa), kt, f4(mean.(r.rdu)), f4(mean.(r.rdu_cpmodel)), f4(mean.(r.rdcp)), f4(mean.(r.rdalpha)),
                f4(r.dcpdT), join([@sprintf("%.4f", x) for x in r.cpres_at], ","), join([@sprintf("%.10g", x) for x in Z[s, :]], ","))
    end
end

# ---- summary of the whole output file
E = read_table(out)
ec(n; T = Float64) = column(E, n; T = T)
eq1, eq2 = ec("eq_S_ref"; T = String) .== "true", ec("eq_tol2"; T = String) .== "true"
el1, el2 = ec("eligible"; T = String) .== "true", ec("eligible_tol2"; T = String) .== "true"
stab, bcore, xc = ec("stable"; T = String), ec("bound_core"; T = String), ec("X_class"; T = Int)
kt = (ec("RDkT_mean_1_1") .+ ec("RDkT_mean_1_2")) ./ 2
Sk = ec("S_kappa")
println("\n", basename(out), ": ", length(eq1), " points")
for (name, eq, el) in (("density tolerance S_ref", eq1, el1), ("second tolerance $(TOL2) S_ref", eq2, el2))
    @printf("\n%s: %d within, %d eligible\n", name, count(eq), count(el))
    @printf("  not eligible: core parameter at a bound %d, second liquid %d, vapor %d, stability not computed %d, properties not finite %d\n",
            count(eq .& (bcore .!= "")), count(eq .& (stab .== "unstable_liquid")), count(eq .& (stab .== "unstable_vapour")),
            count(eq .& (stab .== "failed")), count(eq .& (stab .== "not_tested")))
    for (c, (cname, _, _)) in enumerate(X_CLASSES)
        k = findall(el .& (xc .== c))
        if isempty(k)
            @printf("  %-17s    0 points\n", cname)
            continue
        end
        v = sort(kt[k])
        b = k[argmin(Sk[k])]
        @printf("  %-17s %4d points; mean RD of kappa_T %+.1f to %+.1f %% (median %+.1f); lowest S_kappa %.3e (start %d): RD kappa_T %+.2f/%+.2f %%\n",
                cname, length(k), v[1], v[end], v[(length(v)+1)÷2], Sk[b], ec("start"; T = Int)[b], ec("RDkT_mean_1_1")[b], ec("RDkT_mean_1_2")[b])
    end
end
println("\n", now(), "  written: ", normpath(out))
