# STABILITY ALONG THE CONTINUATIONS OF CLASSES A AND C: the conditions of eligibility at their refined steps.
#
# choose_bin.jl records whether each step of the refinement is eligible (CSV/refine_runs.csv), not why. This script
# repeats, at every step of the continuations of the classes X >= 0.99 (A) and 0.5 <= X < 0.9 (C), the conditions of
# eligibility of eval_point (bin_eval.jl): sigma, epsilon and lambda_r inside their bounds, and a single stable liquid
# at the 22 points of our density (tangent-plane distance on the 47 trial compositions of X_GRID). With the density
# tolerance, these conditions must reproduce the eligibility that choose_bin.jl recorded at every step.
#
# Run from this folder (after choose_bin.jl):
#   julia -t 8 --project=julia_env tools/refine_stability.jl > logs/refine_stability.log
# Writes CSV/refine_stability.csv.
include(joinpath(@__DIR__, "..", "bin_common.jl"))
include(joinpath(@__DIR__, "..", "bin_eval.jl"))
using Printf, Dates

const HERE = normpath(joinpath(@__DIR__, ".."))
const CLASSES_CHECKED = (1, 3)                       # A: X >= 0.99; C: 0.5 <= X < 0.9
println("================ STABILITY ALONG THE CONTINUATIONS OF CLASSES A AND C ================")
println(now(), "  Clapeyron ", pkgversion(Clapeyron), "; threads: ", Threads.nthreads())
ok_all = true
check(ok, what) = (global ok_all &= ok; println(ok ? "  ok       " : "  PROBLEM  ", what); ok)

data = load_density()
tmpl = make_template()
S_ref, S_tol2 = S_tolerances()
TOL2 = S_tol2 / S_ref
lo, hi = [BOUNDS_LO; BOUNDS_LO], [BOUNDS_HI; BOUNDS_HI]

tab = read_table(joinpath(HERE, "CSV", "refine_runs.csv"))
col(n; T = Float64) = column(tab, n; T = T)
job, cls, st = col("job"; T = Int), col("class"; T = Int), col("start"; T = Int)
w, SS, Xall = col("w"), col("S_over_S_ref"), col("X_all")
el1, el2 = col("eligible"; T = String) .== "true", col("eligible_tol2"; T = String) .== "true"
kt11, kt12, Sk = col("RDkT_mean_1_1"), col("RDkT_mean_1_2"), col("S_kappa")
Z = hcat([col(n) for n in ZNAMES]...)
rows = findall(in(CLASSES_CHECKED), cls)
println("steps of CSV/refine_runs.csv in classes ", join([X_CLASSES[c][1] for c in CLASSES_CHECKED], " and "), ": ",
        length(rows), " (", length(unique(job[rows])), " continuations)")
flush(stdout)

# the conditions of eligibility at every step
res = Vector{Any}(undef, length(rows))
t0 = time()
Threads.@threads :dynamic for k in eachindex(rows)
    i = rows[k]
    z = Z[i, :]
    res[k] = (bound = at_bound(z, lo, hi, (2, 3, 4, 8, 9, 10)), s = stability(model_at(tmpl, z), data))
end
@printf("stability tests done in %.1f min\n\n", (time() - t0) / 60)

liquid(s) = s.status == :stable ? "one liquid" :
            s.status == :unstable_liquid ? @sprintf("second liquid (tpd %.3g, %s at %.2f K, trial x_LM %.3g)", s.tpd, s.mix, s.T, s.xw) :
            string(s.status)
function why_not(i, r)                               # the conditions a step fails, for the second tolerance
    v = String[]
    isempty(r.bound) || push!(v, "at a bound: " * r.bound)
    r.s.status == :stable || push!(v, r.s.status == :unstable_liquid ? "second liquid" : string(r.s.status))
    SS[i] > TOL2 && push!(v, "S above the second tolerance")
    return isempty(v) ? "-" : join(v, "; ")
end

# per continuation: the steps, their density objective, kappa_T, the liquid and the recorded eligibility
for j in unique(job[rows])
    ks = [k for k in eachindex(rows) if job[rows[k]] == j]
    i1, iN = rows[ks[1]], rows[ks[end]]
    fam = Z[i1, 1] > Z[i1, 7] ? "LM the chain" : "CA the chain"
    @printf("continuation %d (class %s, start %d): %s; m of LM %.2f to %.2f, m of CA %.2f to %.2f\n", j,
            "ABCDE"[cls[i1]], st[i1], fam, Z[i1, 1], Z[iN, 1], Z[i1, 7], Z[iN, 7])
    println("   w        S/S_ref  X_all    RD kappa_T 1:1 / 1:2 (%)  eligible (S_ref / 2nd)  liquid")
    for k in ks
        i, r = rows[k], res[k]
        @printf("   %-7g  %6.2f   %.4f   %+8.2f / %+8.2f          %-5s / %-5s           %s%s\n", w[i], SS[i], Xall[i],
                kt11[i], kt12[i], el1[i], el2[i], liquid(r.s), isempty(r.bound) ? "" : "; at a bound: " * r.bound)
    end
    println()
end

# CSV
open(joinpath(HERE, "CSV", "refine_stability.csv"), "w") do io
    println(io, "# stability along the continuations of classes A and C (tools/refine_stability.jl): the tangent-plane test of ",
            "eval_point at the 22 points of our density (second liquid below tpd = $(TPD_TOL)); bound_core: sigma, epsilon ",
            "or lambda_r at a bound; eligible, eligible_tol2: as recorded by choose_bin.jl")
    println(io, "job,class,start,w,S_over_S_ref,X_all,RDkT_mean_1_1,RDkT_mean_1_2,eligible,eligible_tol2,bound_core,",
            "stable,tpd_min,tpd_T_K,tpd_mixture,tpd_x_LM_trial,pbubble_over_p,not_eligible_tol2_because")
    for (k, i) in enumerate(rows)
        r = res[k]
        @printf(io, "%d,%d,%d,%g,%.5f,%.6f,%.4f,%.4f,%s,%s,%s,%s,%.4e,%.2f,%s,%.4g,%.4g,%s\n", job[i], cls[i], st[i], w[i],
                SS[i], Xall[i], kt11[i], kt12[i], el1[i], el2[i], r.bound, r.s.status, r.s.tpd, r.s.T, r.s.mix, r.s.xw,
                r.s.pbubble_rel, why_not(i, r))
    end
end
println("written: CSV/refine_stability.csv\n")

# checks: the conditions reproduce the recorded eligibility
println("checks:")
exp1 = [isempty(res[k].bound) && res[k].s.status == :stable && SS[rows[k]] <= 1.0 for k in eachindex(rows)]
exp2 = [isempty(res[k].bound) && res[k].s.status == :stable && SS[rows[k]] <= TOL2 for k in eachindex(rows)]
check(exp1 == el1[rows], @sprintf("eligibility within S_ref reproduced at %d of %d steps", count(exp1 .== el1[rows]), length(rows)))
check(exp2 == el2[rows], @sprintf("eligibility within the second tolerance (%.2f S_ref) reproduced at %d of %d steps", TOL2,
                                  count(exp2 .== el2[rows]), length(rows)))

# summary of the two classes; "closest to kappa_T" is the lowest S_kappa, the criterion of the choice
println("\nsummary (closest to kappa_T: lowest S_kappa, as in the choice):")
best(ks) = ks[argmin([Sk[rows[k]] for k in ks])]
for c in CLASSES_CHECKED
    ks = [k for k in eachindex(rows) if cls[rows[k]] == c]
    e1 = [k for k in ks if el1[rows[k]]]
    e2 = [k for k in ks if el2[rows[k]]]
    in1 = [k for k in ks if SS[rows[k]] <= 1.0]
    uns = [k for k in ks if res[k].s.status == :unstable_liquid]
    bnd = [k for k in ks if !isempty(res[k].bound)]
    xlo, xhi = X_CLASSES[c][2], X_CLASSES[c][3]                  # steps held at an edge of the class by its penalty
    edge = [k for k in ks if (isfinite(xlo) && Xall[rows[k]] - xlo < 0.0025) || (isfinite(xhi) && xhi - Xall[rows[k]] < 0.0025)]
    @printf("  class %s: %d steps; %d within S_ref, %d of them eligible; %d eligible within the second tolerance; lowest S %.2f S_ref\n",
            "ABCDE"[c], length(ks), length(in1), length(e1), length(e2), minimum(SS[rows[k]] for k in ks))
    @printf("    steps with a second liquid: %d (tpd %.3g to %.3g); with sigma, epsilon or lambda_r at a bound: %d; X at an edge of the class: %d\n",
            length(uns), maximum(res[k].s.tpd for k in uns), minimum(res[k].s.tpd for k in uns), length(bnd), length(edge))
    for k in e1
        i = rows[k]
        @printf("    eligible within S_ref: continuation %d, w = %g: S %.2f S_ref, RD kappa_T %+.2f / %+.2f %%\n", job[i], w[i],
                SS[i], kt11[i], kt12[i])
    end
    ins = [k for k in in1 if !el1[rows[k]]]
    if !isempty(ins)
        kb = best(ins)
        @printf("    within S_ref but not eligible: %d steps (%s); closest to kappa_T: continuation %d, w = %g: RD %+.4f / %+.4f %%\n",
                length(ins), join(unique(why_not(rows[k], res[k]) for k in ins), ", "), job[rows[kb]], w[rows[kb]],
                kt11[rows[kb]], kt12[rows[kb]])
    end
    kb = best(ks)
    @printf("    closest to kappa_T: continuation %d, w = %g: RD %+.2f / %+.2f %%, S %.2f S_ref, %s\n", job[rows[kb]], w[rows[kb]],
            kt11[rows[kb]], kt12[rows[kb]], SS[rows[kb]], liquid(res[kb].s))
    if !isempty(e2)
        kc = best(e2)
        @printf("    closest to kappa_T among the eligible steps: continuation %d, w = %g: RD %+.2f / %+.2f %%, S %.2f S_ref\n",
                job[rows[kc]], w[rows[kc]], kt11[rows[kc]], kt12[rows[kc]], SS[rows[kc]])
    end
end
println("\nAll checks passed: ", ok_all)
