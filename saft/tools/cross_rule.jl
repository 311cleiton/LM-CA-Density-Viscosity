# CROSS-ASSOCIATION RULE (task 2.2 of reports/2026-11-30-TODO-manuscript-v03-LM-CA.md, group 17 of TODO.md).
#
# bin_common.jl combines the association energies of LM and CA by their arithmetic mean (Clapeyron's :dufal rule).
# Dufal et al. (2015) propose the geometric mean. The two differ most when the energies differ.
# This script asks whether the rule decides which classes of association split the mixtures into two liquids,
# and whether it changes the four sets of the manuscript.
#
# The rule: eps_HB,12 = sqrt(eps_HB,1 eps_HB,2) for the pairs H(LM)-e(CA) and e(LM)-H(CA); K_12 as in bin_common.jl
# (Dufal et al.); everything else unchanged. setparams! of bin_common.jl is redefined below, for this script only.
#
# Steps:
#   (a) the sets B, D, E and A2 of CSV/parameter_sets.csv: a fit of the density with the geometric rule from the set (all
#       12 parameters), then the refinement toward kappa_T of choose_bin.jl, with the class penalty of the set's class;
#       every step evaluated. The set with the geometric rule: the eligible step of lowest S_kappa within the tolerance
#       of the original set (S_ref, or the second tolerance for a set with the suffix 2), in the class of the original set.
#   (b) the first n_scan starts of the scan (the draws of PE_bin_scan.jl: seed 7, 4096 starts), fitted with the geometric
#       rule as in PE_bin_scan.jl (200 iterations) and evaluated; the share of second liquids among the
#       density-equivalent fits, by class, against the same starts with the arithmetic rule (CSV/scan_eval.csv).
#
# Run from this folder:
#   julia -t 8 --project=julia_env tools/cross_rule.jl [n_scan=1024] [maxit=200] > logs/cross_rule.log
# Writes CSV/cross_rule_sets.csv, CSV/cross_rule_refine.csv, CSV/cross_rule_fits.csv and CSV/cross_rule_eval.csv.

include(joinpath(@__DIR__, "..", "bin_common.jl"))
include(joinpath(@__DIR__, "..", "bin_eval.jl"))
using Dates

n_scan = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 1024
maxit  = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 200
const HERE = normpath(joinpath(@__DIR__, ".."))
csv(f) = joinpath(HERE, "CSV", f)
const SCAN_SEED, SCAN_N = 7, 4096                  # the draws of PE_bin_scan.jl (CSV/scan_fits.csv)
const W_SEQ = (10.0, 3.0, 1.0, 0.3, 0.1, 0.03, 0.01, 0.003, 0.001)
const SK_STOP = 1e-6
const MU = 1e4

# ------------------------------------------------------------------ the geometric rule (redefines bin_common.jl)
function setparams!(m, z)
    p = m.params
    s, c = SELF_POS[], CROSS_POS[]
    σ = (z[2] * 1e-10, z[8] * 1e-10)
    ε = (z[3], z[9])
    λ = (z[4], z[10])
    εhb = (z[5], z[11])
    K = (exp(z[6]) * 1e-30, exp(z[12]) * 1e-30)
    for i in 1:2
        p.segment.values[i] = z[6(i-1)+1]
        p.sigma.values[i, i] = σ[i]
        p.epsilon.values[i, i] = ε[i]
        p.lambda_r.values[i, i] = λ[i]
        p.epsilon_assoc.values.values[s[i]] = εhb[i]
        p.bondvol.values.values[s[i]] = K[i]
    end
    σ12 = (σ[1] + σ[2]) / 2
    ε12 = sqrt(ε[1] * ε[2] * σ[1]^3 * σ[2]^3) / σ12^3
    λ12 = 3 + sqrt((λ[1] - 3) * (λ[2] - 3))
    for (i, j) in ((1, 2), (2, 1))
        p.sigma.values[i, j] = σ12
        p.epsilon.values[i, j] = ε12
        p.lambda_r.values[i, j] = λ12
    end
    εhb12 = sqrt(εhb[1] * εhb[2])                       # geometric mean (Dufal et al. 2015)
    K12 = ((cbrt(K[1]) + cbrt(K[2])) / 2)^3
    for k in c
        p.epsilon_assoc.values.values[k] = εhb12
        p.bondvol.values.values[k] = K12
    end
    return m
end

println("================ CROSS-ASSOCIATION RULE (geometric mean of eps_HB): saft (p03-viscosity) ================")
println(now(), "  Clapeyron ", pkgversion(Clapeyron), "; threads: ", Threads.nthreads(), "; scan starts: ", n_scan, "; maxit: ", maxit)
data = load_density()
tmpl = make_template()
B    = load_bergua()
jb   = joback_ideal()
S_ref, S_tol2 = S_tolerances()
nB = sum(b -> length(b.T), B)
lo, hi = [BOUNDS_LO; BOUNDS_LO], [BOUNDS_HI; BOUNDS_HI]
let z = [3.0, 4.0, 360.0, 13.0, 3000.0, log(0.01), 3.7, 4.2, 390.0, 15.0, 1.0, log(0.01)]
    m = model_at(tmpl, z)
    e12 = m.params.epsilon_assoc[1, 2][1, 2]
    @printf("check of the rule: eps_HB 3000 K and 1 K give a cross energy of %.2f K (geometric mean %.2f K)\n", e12, sqrt(3000.0))
    abs(e12 - sqrt(3000.0)) < 1e-9 || error("the geometric rule is not in effect")
end
flush(stdout)

mean(v) = sum(v) / length(v)
maxabs(e) = maximum(maximum(abs.(v)) for v in e.rdkT)
const EVAL_HDR = "S_over_S_ref,eq_S_ref,eq_tol2,stable,eligible,eligible_tol2,X_LM,X_CA,X_all,X_class,S_kappa,RDkT_mean_1_1,RDkT_mean_1_2,RDkT_maxabs," *
                 "RDCp_mean_1_1,RDCp_mean_1_2,dCpdT_1_1,dCpdT_1_2,bound_all"
evline(e) = @sprintf("%.5f,%s,%s,%s,%s,%s,%.6f,%.6f,%.6f,%d,%.6e,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%s", e.S / S_ref, e.eq1, e.eq2,
                     e.stable, e.eligible1, e.eligible2, e.XLM, e.XCA, e.Xall, e.Xclass, e.S_kappa, mean(e.rdkT[1]), mean(e.rdkT[2]),
                     maxabs(e), mean(e.rdcp[1]), mean(e.rdcp[2]), e.dcpdT[1], e.dcpdT[2], e.bound_all)
zstr(z) = join([@sprintf("%.10g", x) for x in z], ",")

# ------------------------------------------------------------------ (a) the four sets
function kappa_liq(m, p, T, x)
    V = vliq(m, p, T, x)
    isfinite(V) || return V
    return CL.VT_isothermal_compressibility(m, V, T, x)
end
function xall_liq(m; T = 298.15, p = 1e5, x = [0.5, 0.5])
    V = vliq(m, p, T, x)
    isfinite(V) || return V
    Xs = CL.X(m, V, T, x)
    return x[1] * sum(Xs[1]) / length(Xs[1]) + x[2] * sum(Xs[2]) / length(Xs[2])
end
function refine_residuals(z, w, Xlo, Xhi)
    T = eltype(z)
    try
        m = model_at(tmpl, z)
        rd = residuals(tmpl, z, data)
        r = Vector{T}(undef, nB + length(rd) + 2)
        k = 0
        for b in B, i in eachindex(b.T)
            k += 1
            r[k] = log(kappa_liq(m, P_BERGUA, b.T[i], b.x) / b.kT[i]) / sqrt(nB)
        end
        sw = sqrt(w / S_tol2)
        for j in eachindex(rd)
            r[nB+j] = sw * rd[j]
        end
        XA = xall_liq(m)
        r[end-1] = sqrt(MU) * max(zero(T), XA - Xhi) / 0.01
        r[end] = sqrt(MU) * max(zero(T), Xlo - XA) / 0.01
        return r
    catch
        return fill(T(NaN), nB + sum(d -> length(d.T), data) + 2)
    end
end
function class_limits(c)
    _, a, b = X_CLASSES[c]
    δ = 0.002 * (isfinite(b - a) ? (b - a) : 1.0)
    return (isfinite(a) ? a + δ : a, isfinite(b) ? b - δ : b)
end
function refine_path(z0, c)
    Xlo, Xhi = class_limits(c)
    z = copy(z0)
    path = Any[]
    for w in W_SEQ
        zr, _, its, status = lm_fit(x -> refine_residuals(x, w, Xlo, Xhi), z, lo, hi, collect(1:12); maxit = maxit)
        S = sum(abs2, residuals(tmpl, zr, data))
        Skr = sum(abs2, refine_residuals(zr, w, Xlo, Xhi)[1:nB])
        push!(path, (w = w, z = zr, S = S, its = its, status = status))
        S > S_tol2 && break
        Skr < SK_STOP && break
        z = zr
    end
    return path
end

gt = read_table(csv("parameter_sets.csv"))
gz(g) = [column(gt, n)[findfirst(==(g), column(gt, "group"; T = String))] for n in ZNAMES]
SETS = [("B", 2, 1), ("D", 4, 1), ("E", 5, 1), ("A2", 1, 2)]        # (set, class, tolerance)
println("\n(a) The four sets with the geometric rule")
res_a = Vector{Any}(undef, length(SETS))
Threads.@threads :dynamic for k in eachindex(SETS)
    g, c, tol = SETS[k]
    z0 = gz(g)
    e0 = eval_point(tmpl, z0, data, B, jb, S_ref, S_tol2)                     # the set as it is, with the geometric rule
    z1, S1, it1, st1 = lm_fit(x -> residuals(tmpl, x, data), z0, lo, hi, collect(1:12); maxit = 300)
    e1 = eval_point(tmpl, z1, data, B, jb, S_ref, S_tol2)
    path = refine_path(z1, c)
    steps = Any[(w = p.w, z = p.z, its = p.its, status = p.status, e = (try eval_point(tmpl, p.z, data, B, jb, S_ref, S_tol2) catch; nothing end)) for p in path]
    res_a[k] = (g = g, c = c, tol = tol, z0 = z0, e0 = e0, z1 = z1, e1 = e1, it1 = it1, steps = steps)
end
open(csv("cross_rule_refine.csv"), "w") do io
    println(io, "# tools/cross_rule.jl (a): the sets with the geometric mean of eps_HB; step 'as is' = the original parameters, 'refit' = the fit of the density, ",
            "then the refinement steps (weight w) with the class penalty of the set's class")
    println(io, "set,step,w,iterations,", EVAL_HDR, ",", join(ZNAMES, ","))
    for r in res_a
        println(io, r.g, ",as_is,NaN,0,", evline(r.e0), ",", zstr(r.z0))
        println(io, r.g, ",refit,NaN,", r.it1, ",", evline(r.e1), ",", zstr(r.z1))
        for s in r.steps
            s.e === nothing && continue
            @printf(io, "%s,refine,%.4g,%d,%s,%s\n", r.g, s.w, s.its, evline(s.e), zstr(s.z))
        end
    end
end
cands = Any[]
for r in res_a
    @printf("  %-3s as is: S %.2f S_ref, X_all %.4f, class %s, %s; mean RD kappa_T %+.2f/%+.2f %%\n", r.g, r.e0.S / S_ref, r.e0.Xall,
            r.e0.Xclass > 0 ? "ABCDE"[r.e0.Xclass] : '-', r.e0.stable, mean(r.e0.rdkT[1]), mean(r.e0.rdkT[2]))
    @printf("      refit: S %.2f S_ref (%d iterations), X_all %.4f, class %s, %s; mean RD kappa_T %+.2f/%+.2f %%\n", r.e1.S / S_ref, r.it1, r.e1.Xall,
            r.e1.Xclass > 0 ? "ABCDE"[r.e1.Xclass] : '-', r.e1.stable, mean(r.e1.rdkT[1]), mean(r.e1.rdkT[2]))
    ok = Any[s for s in r.steps if s.e !== nothing && (r.tol == 1 ? s.e.eligible1 : s.e.eligible2) && s.e.Xclass == r.c]
    if (r.tol == 1 ? r.e1.eligible1 : r.e1.eligible2) && r.e1.Xclass == r.c
        push!(ok, (w = NaN, z = r.z1, its = r.it1, status = :refit, e = r.e1))
    end
    if isempty(ok)
        println("      no eligible step in class ", "ABCDE"[r.c])
        continue
    end
    b = ok[argmin([s.e.S_kappa for s in ok])]
    push!(cands, (g = r.g, b = b))
    e = b.e
    @printf("      set with the geometric rule: S %.2f S_ref, X_all %.4f, kappa_T within %.2f %% at every point, Cp mean RD %+.1f/%+.1f %%, dCp/dT %.2f/%.2f\n",
            e.S / S_ref, e.Xall, maxabs(e), mean(e.rdcp[1]), mean(e.rdcp[2]), e.dcpdT[1], e.dcpdT[2])
end
open(csv("cross_rule_sets.csv"), "w") do io
    println(io, "# tools/cross_rule.jl (a): each set refitted with the geometric mean of eps_HB, the eligible step of lowest S_kappa in its class and tolerance")
    println(io, "set,w,", EVAL_HDR, ",", join(ZNAMES, ","))
    for c in cands
        @printf(io, "%s_geo,%.4g,%s,%s\n", c.g, c.b.w, evline(c.b.e), zstr(c.b.z))
    end
end
flush(stdout)

# ------------------------------------------------------------------ (b) the scan starts
println("\n(b) The first $(n_scan) starts of the scan with the geometric rule")
function draws(rng, n)                             # as PE_bin_scan.jl
    U = lhs(rng, n, 12)
    Z = [lo[k] + U[s, k] * (hi[k] - lo[k]) for s in 1:n, k in 1:12]
    for s in 1:n, i in 1:2
        Z[s, 6(i-1)+2] = start_sigma(Z[s, 6(i-1)+1], i)
    end
    return Z
end
function fit_start(z0)
    best = (z = z0, S = Inf)
    for f in (1.0, 0.75, 1.35)
        z = copy(z0)
        for i in 1:2
            z[6(i-1)+3] = start_eps(z[6(i-1)+1], z[6(i-1)+4], f)
        end
        z1, S1, _, _ = lm_fit(x -> residuals(tmpl, x, data), z, lo, hi, [2, 3, 8, 9]; maxit = 200)
        if isfinite(S1)
            best = (z = z1, S = S1)
            break
        end
    end
    isfinite(best.S) || return (z = z0, S = Inf, it = 0, status = :infeasible)
    z, S, it, st = lm_fit(x -> residuals(tmpl, x, data), best.z, lo, hi, collect(1:12); maxit = maxit)
    return (z = z, S = S, it = it, status = st)
end
Z = draws(MersenneTwister(SCAN_SEED), SCAN_N)
# the draws must be those of the scan: the starting m, lambda_r, eps_HB and ln K of CSV/scan_fits.csv are not stored,
# so the check is the fit of the arithmetic rule, which is not rerun here; the draws are recomputed with the same code
fits = Vector{Any}(undef, n_scan)
t0 = time()
ndone = Threads.Atomic{Int}(0)
Threads.@threads :dynamic for s in 1:n_scan
    fits[s] = try
        fit_start(Z[s, :])
    catch
        (z = Z[s, :], S = Inf, it = 0, status = :error)
    end
    nd = Threads.atomic_add!(ndone, 1) + 1
    if nd % 64 == 0 || nd == n_scan
        @printf("%s  %d of %d fits, %.1f min\n", Dates.format(now(), "HH:MM"), nd, n_scan, (time() - t0) / 60)
        flush(stdout)
    end
end
open(csv("cross_rule_fits.csv"), "w") do io
    println(io, "# tools/cross_rule.jl (b): starts 1-$(n_scan) of the scan draws (seed $(SCAN_SEED), $(SCAN_N) starts) fitted with the geometric mean of eps_HB")
    println(io, "start,S,S_over_S_ref,iterations,status,", join(ZNAMES, ","))
    for s in 1:n_scan
        f = fits[s]
        @printf(io, "%d,%.6e,%.5f,%d,%s,%s\n", s, f.S, f.S / S_ref, f.it, f.status, zstr(f.z))
    end
end
sel = findall(s -> isfinite(fits[s].S) && fits[s].S <= S_tol2 * (1 + 1e-9), 1:n_scan)
evs = Vector{Any}(undef, length(sel))
Threads.@threads :dynamic for q in eachindex(sel)
    evs[q] = try
        eval_point(tmpl, fits[sel[q]].z, data, B, jb, S_ref, S_tol2)
    catch
        nothing
    end
end
open(csv("cross_rule_eval.csv"), "w") do io
    println(io, "# tools/cross_rule.jl (b): evaluation (eval_point) of the fits of CSV/cross_rule_fits.csv within the second tolerance, geometric rule")
    println(io, "start,", EVAL_HDR, ",", join(ZNAMES, ","))
    for (q, s) in enumerate(sel)
        evs[q] === nothing && continue
        println(io, s, ",", evline(evs[q]), ",", zstr(fits[s].z))
    end
end

# the same starts with the arithmetic rule (the scan of the manuscript)
se = read_table(csv("scan_eval.csv"))
sst = column(se, "start"; T = Int)
keep = findall(<=(n_scan), sst)
ar_eq = column(se, "eq_S_ref"; T = String)[keep] .== "true"
ar_cls = column(se, "X_class"; T = Int)[keep]
ar_stab = column(se, "stable"; T = String)[keep]
ar_el = column(se, "eligible"; T = String)[keep] .== "true"
geo = [evs[q] for q in eachindex(sel) if evs[q] !== nothing]
println("\nDensity-equivalent fits (within S_ref) of starts 1-$(n_scan), by class: number, with a second liquid, eligible")
println("  class | arithmetic rule (the scan)      | geometric rule")
for c in 1:5
    ka = findall(i -> ar_eq[i] && ar_cls[i] == c, eachindex(keep))
    na2 = count(i -> ar_stab[i] == "unstable_liquid", ka)
    kg = filter(e -> e.eq1 && e.Xclass == c, geo)
    ng2 = count(e -> e.stable == :unstable_liquid, kg)
    @printf("  %s     | %4d, second liquid %4d (%3.0f%%), eligible %4d | %4d, second liquid %4d (%3.0f%%), eligible %4d\n", "ABCDE"[c],
            length(ka), na2, 100 * na2 / max(1, length(ka)), count(i -> ar_el[i], ka),
            length(kg), ng2, 100 * ng2 / max(1, length(kg)), count(e -> e.eligible1, kg))
end
ta = count(ar_eq); ta2 = count(i -> ar_eq[i] && ar_stab[i] == "unstable_liquid", eachindex(keep))
tg = count(e -> e.eq1, geo); tg2 = count(e -> e.eq1 && e.stable == :unstable_liquid, geo)
@printf("  all   | %4d, second liquid %4d (%3.0f%%)                  | %4d, second liquid %4d (%3.0f%%)\n", ta, ta2, 100 * ta2 / max(1, ta), tg, tg2, 100 * tg2 / max(1, tg))
println("\n", now(), "  written: CSV/cross_rule_refine.csv, CSV/cross_rule_sets.csv, CSV/cross_rule_fits.csv, CSV/cross_rule_eval.csv")
