# CHEMICALLY TYPICAL ASSOCIATION (task 2.1 of reports/2026-11-30-TODO-manuscript-v03-LM-CA.md, group 17 of TODO.md).
#
# Typical association parameters: for LM, those of the SAFT-VR Mie alcohols
# of the Clapeyron.jl database (methanol to 1-butanol: K = 62.3-106.6 Å³, eps_HB/k = 2062-2834 K); for CA, those of the
# COOH group of SAFT-gamma Mie (eps_HB/k = 6428 K, K = 0.81 Å³), above the upper bound eps_HB/k = 6000 K of
# the fits. This script asks whether sets with typical association parameters reproduce our density, kappa_T and the
# stability of the liquid, and what class of association and heat capacity they give.
#
# Variants (the other parameters free within the bounds of bin_common.jl):
#   T1  K_LM fixed at 62.309 Å³ (ethanol, 1-propanol and 1-butanol in the database), eps_HB,LM in [1500, 3500] K; CA
#       free, with the upper bound of eps_HB,CA raised to 8000 K
#   T2  T1 with K_CA fixed at 0.8062 Å³ (COOH of SAFT-gamma Mie) and eps_HB,CA in [5000, 8000] K
#   B8  the bound test: from the sets D and E of CSV/parameter_sets.csv, a fit of the density with the upper bound of
#       eps_HB at 8000 K for both species, all 12 parameters free
# Steps for T1 and T2: n_starts Latin-hypercube starts each, fitted in the two stages of PE_bin_scan.jl (sigma and
# epsilon, then every free parameter, maxit iterations); every fit within the second density tolerance evaluated by
# eval_point (bin_eval.jl); a refinement toward kappa_T as in choose_bin.jl but without the class penalty (the class is a
# result here), from the eligible fits of lowest S_kappa; every step evaluated. The set of a variant is its eligible
# point of lowest S_kappa, within S_ref (tolerance 1) and within the second tolerance (tolerance 2). The pressure effect
# of these sets is computed in the entropy_scaling folder.
#
# Run from this folder:
#   julia -t 8 --project=julia_env tools/typical_assoc.jl [n_starts=256] [maxit=200] [n_ref=6] > logs/typical_assoc.log
# Writes CSV/typical_fits.csv, CSV/typical_eval.csv, CSV/typical_refine.csv and CSV/typical_sets.csv.

include(joinpath(@__DIR__, "..", "bin_common.jl"))
include(joinpath(@__DIR__, "..", "bin_eval.jl"))
using Dates

n_starts = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 256
maxit    = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 200
n_ref    = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 6
const HERE   = normpath(joinpath(@__DIR__, ".."))
csv(f) = joinpath(HERE, "CSV", f)
const K_ALC  = 6.2309e-29 * 1e30         # Å³: ethanol, 1-propanol, 1-butanol (SAFTVRMie_assoc.csv of the database)
const K_COOH = 8.062e-31 * 1e30          # Å³: COOH-COOH of SAFT-gamma Mie (SAFTgammaMie_assoc.csv)
const SEED   = 11
const W_SEQ  = (10.0, 3.0, 1.0, 0.3, 0.1, 0.03, 0.01, 0.003, 0.001)   # as choose_bin.jl
const SK_STOP = 1e-6

println("================ CHEMICALLY TYPICAL ASSOCIATION: saft (p03-viscosity) ================")
println(now(), "  Clapeyron ", pkgversion(Clapeyron), "; threads: ", Threads.nthreads(), "; starts per variant: ", n_starts,
        "; maxit: ", maxit, "; refinements per variant: ", n_ref)
data = load_density()
tmpl = make_template()
B    = load_bergua()
jb   = joback_ideal()
S_ref, S_tol2 = S_tolerances()
nB = sum(b -> length(b.T), B)
@printf("S_ref = %.4e, second tolerance %.2f S_ref\n", S_ref, S_tol2 / S_ref)
flush(stdout)

# ------------------------------------------------------------------ variants
function variant(name)
    lo, hi = [BOUNDS_LO; BOUNDS_LO], [BOUNDS_HI; BOUNDS_HI]
    fixed = Dict{Int,Float64}()
    if name in ("T1", "T2")
        fixed[6] = log(K_ALC)
        lo[5], hi[5] = 1500.0, 3500.0
        hi[11] = 8000.0
    end
    if name == "T2"
        fixed[12] = log(K_COOH)
        lo[11], hi[11] = 5000.0, 8000.0
    end
    if name == "B8"
        hi[5], hi[11] = 8000.0, 8000.0
    end
    for (k, x) in fixed
        lo[k], hi[k] = x, x
    end
    return (name = name, lo = lo, hi = hi, fixed = fixed, free = [k for k in 1:12 if !haskey(fixed, k)])
end
VARIANTS = [variant("T1"), variant("T2")]

# ------------------------------------------------------------------ fits
function draws(v, rng, n)
    U = lhs(rng, n, 12)
    Z = [v.lo[k] + U[s, k] * (v.hi[k] - v.lo[k]) for s in 1:n, k in 1:12]
    for s in 1:n
        for (k, x) in v.fixed
            Z[s, k] = x
        end
        for i in 1:2
            Z[s, 6(i-1)+2] = start_sigma(Z[s, 6(i-1)+1], i)
        end
    end
    return Z
end
function fit_start(v, z0)
    best = (z = z0, S = Inf)
    for f in (1.0, 0.75, 1.35)
        z = copy(z0)
        for i in 1:2
            z[6(i-1)+3] = start_eps(z[6(i-1)+1], z[6(i-1)+4], f)
        end
        z1, S1, _, _ = lm_fit(x -> residuals(tmpl, x, data), z, v.lo, v.hi, [2, 3, 8, 9]; maxit = 200)
        if isfinite(S1)
            best = (z = z1, S = S1)
            break
        end
    end
    isfinite(best.S) || return (z = z0, S = Inf, it = 0, status = :infeasible)
    z, S, it, st = lm_fit(x -> residuals(tmpl, x, data), best.z, v.lo, v.hi, v.free; maxit = maxit)
    return (z = z, S = S, it = it, status = st)
end

jobs = [(v, s) for v in VARIANTS for s in 1:n_starts]
Zs = Dict(v.name => draws(v, MersenneTwister(SEED + (v.name == "T2")), n_starts) for v in VARIANTS)
fits = Vector{Any}(undef, length(jobs))
t0 = time()
ndone = Threads.Atomic{Int}(0)
Threads.@threads :dynamic for j in eachindex(jobs)
    v, s = jobs[j]
    fits[j] = try
        fit_start(v, Zs[v.name][s, :])
    catch err
        (z = Zs[v.name][s, :], S = Inf, it = 0, status = :error)
    end
    nd = Threads.atomic_add!(ndone, 1) + 1
    if nd % 64 == 0 || nd == length(jobs)
        @printf("%s  %d of %d fits, %.1f min\n", Dates.format(now(), "HH:MM"), nd, length(jobs), (time() - t0) / 60)
        flush(stdout)
    end
end
open(csv("typical_fits.csv"), "w") do io
    println(io, "# fits of tools/typical_assoc.jl (variants T1 and T2), from Latin-hypercube starts (seed $(SEED) for T1, $(SEED + 1) for T2); S_ref = ",
            @sprintf("%.6e", S_ref))
    println(io, "variant,start,S,S_over_S_ref,iterations,status,", join(ZNAMES, ","))
    for (j, (v, s)) in enumerate(jobs)
        f = fits[j]
        @printf(io, "%s,%d,%.6e,%.5f,%d,%s,%s\n", v.name, s, f.S, f.S / S_ref, f.it, f.status, join([@sprintf("%.10g", x) for x in f.z], ","))
    end
end
for v in VARIANTS
    S = [fits[j].S for j in eachindex(jobs) if jobs[j][1].name == v.name]
    @printf("%s: %d fits; within S_ref %d, within the second tolerance %d\n", v.name, length(S), count(<=(S_ref), S), count(<=(S_tol2), S))
end
flush(stdout)

# ------------------------------------------------------------------ evaluation of the fits within the second tolerance
sel = findall(j -> isfinite(fits[j].S) && fits[j].S <= S_tol2 * (1 + 1e-9), eachindex(jobs))
evs = Vector{Any}(undef, length(sel))
Threads.@threads :dynamic for q in eachindex(sel)
    evs[q] = try
        eval_point(tmpl, fits[sel[q]].z, data, B, jb, S_ref, S_tol2)
    catch
        nothing
    end
end
mean(v) = sum(v) / length(v)
maxabs(e) = maximum(maximum(abs.(v)) for v in e.rdkT)
f4(v) = join([@sprintf("%.4f", x) for x in v], ",")
const EVAL_HDR = "S_over_S_ref,eq_S_ref,eq_tol2,stable,eligible,eligible_tol2,X_LM,X_CA,X_all,X_class,S_kappa,RDkT_mean_1_1,RDkT_mean_1_2,RDkT_maxabs," *
                 "RDCp_mean_1_1,RDCp_mean_1_2,dCpdT_1_1,dCpdT_1_2,bound_all"
evline(e) = @sprintf("%.5f,%s,%s,%s,%s,%s,%.6f,%.6f,%.6f,%d,%.6e,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%s", e.S / S_ref, e.eq1, e.eq2,
                     e.stable, e.eligible1, e.eligible2, e.XLM, e.XCA, e.Xall, e.Xclass, e.S_kappa, mean(e.rdkT[1]), mean(e.rdkT[2]),
                     maxabs(e), mean(e.rdcp[1]), mean(e.rdcp[2]), e.dcpdT[1], e.dcpdT[2], e.bound_all)
open(csv("typical_eval.csv"), "w") do io
    println(io, "# evaluation (eval_point of bin_eval.jl) of the fits of CSV/typical_fits.csv within the second density tolerance; RD = 100 (model/exp - 1)")
    println(io, "# measured dCpdT: ", join([@sprintf("%s %.4f", b.label, slope(b.T, b.Cp)) for b in B], ", "), " J/mol/K2")
    println(io, "variant,start,", EVAL_HDR, ",", join(ZNAMES, ","))
    for (q, j) in enumerate(sel)
        evs[q] === nothing && continue
        v, s = jobs[j]
        println(io, v.name, ",", s, ",", evline(evs[q]), ",", join([@sprintf("%.10g", x) for x in fits[j].z], ","))
    end
end
println("\nEvaluated fits within the second tolerance (eligible: sigma, epsilon, lambda_r inside their bounds and one liquid at the 22 points):")
for v in VARIANTS
    E = [evs[q] for (q, j) in enumerate(sel) if jobs[j][1].name == v.name && evs[q] !== nothing]
    for (lab, ok) in (("within S_ref", e -> e.eligible1), ("within the second tolerance", e -> e.eligible2))
        el = filter(ok, E)
        cls = join(["ABCDE"[c] * " " * string(count(e -> e.Xclass == c, el)) for c in 1:5], ", ")
        @printf("  %s, %-27s eligible %3d (classes %s)", v.name, lab, length(el), cls)
        isempty(el) || @printf("; mean RD of kappa_T %+.0f to %+.0f %%", extrema([(mean(e.rdkT[1]) + mean(e.rdkT[2])) / 2 for e in el])...)
        println()
    end
    two = count(e -> e.eq1 && e.stable == :unstable_liquid, E)
    @printf("  %s, within S_ref: %d, of which %d predict a second liquid\n", v.name, count(e -> e.eq1, E), two)
end
flush(stdout)

# ------------------------------------------------------------------ refinement toward kappa_T (no class penalty)
function kappa_liq(m, p, T, x)
    V = vliq(m, p, T, x)
    isfinite(V) || return V
    return CL.VT_isothermal_compressibility(m, V, T, x)
end
function refine_residuals(z, w)
    T = eltype(z)
    try
        m = model_at(tmpl, z)
        rd = residuals(tmpl, z, data)
        r = Vector{T}(undef, nB + length(rd))
        k = 0
        for b in B, i in eachindex(b.T)
            k += 1
            r[k] = log(kappa_liq(m, P_BERGUA, b.T[i], b.x) / b.kT[i]) / sqrt(nB)
        end
        sw = sqrt(w / S_tol2)
        for j in eachindex(rd)
            r[nB+j] = sw * rd[j]
        end
        return r
    catch
        return fill(T(NaN), nB + sum(d -> length(d.T), data))
    end
end
function refine_path(v, z0)
    z = copy(z0)
    path = Any[]
    for w in W_SEQ
        zr, _, its, status = lm_fit(x -> refine_residuals(x, w), z, v.lo, v.hi, v.free; maxit = maxit)
        S = sum(abs2, residuals(tmpl, zr, data))
        Skr = sum(abs2, refine_residuals(zr, w)[1:nB])
        push!(path, (w = w, z = zr, S = S, its = its, status = status))
        S > S_tol2 && break
        Skr < SK_STOP && break
        z = zr
    end
    return path
end
# starts: per variant, the eligible fits of lowest S_kappa (within the second tolerance), distinct by 5 % of every range
far(a, b, v) = maximum(abs.(a .- b) ./ max.(v.hi .- v.lo, 1e-12)) > 0.05
rjobs = Tuple{Any,Int,Int}[]                     # (variant, start, row of sel)
for v in VARIANTS
    rows = [q for (q, j) in enumerate(sel) if jobs[j][1].name == v.name && evs[q] !== nothing && evs[q].eligible2 && isfinite(evs[q].S_kappa)]
    taken = Int[]
    for q in rows[sortperm([evs[q].S_kappa for q in rows])]
        length(taken) >= n_ref && break
        all(t -> far(fits[sel[q]].z, fits[sel[t]].z, v), taken) || continue
        push!(taken, q)
        push!(rjobs, (v, jobs[sel[q]][2], q))
    end
end
println("\nRefinement: ", length(rjobs), " continuations, weights ", join(W_SEQ, ", "))
flush(stdout)
paths = Vector{Any}(undef, length(rjobs))
t1 = time()
Threads.@threads :dynamic for k in eachindex(rjobs)
    v, s, q = rjobs[k]
    paths[k] = try
        refine_path(v, fits[sel[q]].z)
    catch err
        println("  continuation $k failed: ", first(sprint(showerror, err), 200))
        Any[]
    end
    @printf("  %s start %d: %d steps, S/S_ref %s\n", v.name, s, length(paths[k]), join([@sprintf("%.2f", p.S / S_ref) for p in paths[k]], " "))
    flush(stdout)
end
@printf("refinement done in %.1f min\n", (time() - t1) / 60)
steps = Any[(variant = rjobs[k][1].name, start = rjobs[k][2], w = p.w, z = p.z, its = p.its, status = p.status) for k in eachindex(rjobs) for p in paths[k]]
sev = Vector{Any}(undef, length(steps))
Threads.@threads :dynamic for k in eachindex(steps)
    sev[k] = try
        eval_point(tmpl, steps[k].z, data, B, jb, S_ref, S_tol2)
    catch
        nothing
    end
end
open(csv("typical_refine.csv"), "w") do io
    println(io, "# refinement of tools/typical_assoc.jl: minimize S_kappa + (w/S_tol2) S (no class penalty), w lowered step by step; every step evaluated")
    println(io, "variant,start,w,iterations,status,", EVAL_HDR, ",", join(ZNAMES, ","))
    for (k, st) in enumerate(steps)
        sev[k] === nothing && continue
        @printf(io, "%s,%d,%.4g,%d,%s,%s,%s\n", st.variant, st.start, st.w, st.its, st.status, evline(sev[k]), join([@sprintf("%.10g", x) for x in st.z], ","))
    end
end

# ------------------------------------------------------------------ the bound test B8, from D and E
gt = read_table(csv("parameter_sets.csv"))
gz(g) = [column(gt, n)[findfirst(==(g), column(gt, "group"; T = String))] for n in ZNAMES]
vb = variant("B8")
b8 = Any[]
for g in ("D", "E")
    z0 = gz(g)
    e0 = eval_point(tmpl, z0, data, B, jb, S_ref, S_tol2)
    z, S, it, st = lm_fit(x -> residuals(tmpl, x, data), z0, vb.lo, vb.hi, vb.free; maxit = 300)
    e1 = eval_point(tmpl, z, data, B, jb, S_ref, S_tol2)
    push!(b8, (g = g, z0 = z0, e0 = e0, z = z, e1 = e1, it = it, st = st))
    @printf("B8 from %s: S/S_ref %.3f -> %.3f (%d iterations, %s); eps_HB LM %.0f -> %.0f K, CA %.0f -> %.0f K; X_all %.4f -> %.4f; mean RD kappa_T %+.2f/%+.2f -> %+.2f/%+.2f %%; dCp/dT %.2f/%.2f -> %.2f/%.2f\n",
            g, e0.S / S_ref, e1.S / S_ref, it, st, z0[5], z[5], z0[11], z[11], e0.Xall, e1.Xall, mean(e0.rdkT[1]), mean(e0.rdkT[2]),
            mean(e1.rdkT[1]), mean(e1.rdkT[2]), e0.dcpdT[1], e0.dcpdT[2], e1.dcpdT[1], e1.dcpdT[2])
end

# ------------------------------------------------------------------ the sets of the variants
println("\nSets of the variants (eligible point of lowest S_kappa, fits and refinement steps):")
cands = Any[]
for v in VARIANTS, it in 1:2
    pool = Any[]
    for (q, j) in enumerate(sel)
        jobs[j][1].name == v.name && evs[q] !== nothing && push!(pool, (src = "fit", start = jobs[j][2], w = NaN, z = fits[j].z, e = evs[q]))
    end
    for (k, st) in enumerate(steps)
        st.variant == v.name && sev[k] !== nothing && push!(pool, (src = "refine", start = st.start, w = st.w, z = st.z, e = sev[k]))
    end
    ok = filter(p -> (it == 1 ? p.e.eligible1 : p.e.eligible2) && isfinite(p.e.S_kappa), pool)
    if isempty(ok)
        println("  $(v.name), tolerance $it: no eligible point")
        continue
    end
    b = ok[argmin([p.e.S_kappa for p in ok])]
    push!(cands, (name = v.name * (it == 2 ? "_tol2" : ""), v = v.name, tol = it, p = b))
    e = b.e
    @printf("  %-8s %s start %d: S %.2f S_ref, X_all %.4f (LM %.4f, CA %.4f), class %s; kappa_T within %.2f %% at every point; Cp mean RD %+.1f/%+.1f %%; dCp/dT %.2f/%.2f\n",
            v.name * (it == 2 ? "_tol2" : ""), b.src, b.start, e.S / S_ref, e.Xall, e.XLM, e.XCA, "ABCDE"[e.Xclass], maxabs(e),
            mean(e.rdcp[1]), mean(e.rdcp[2]), e.dcpdT[1], e.dcpdT[2])
    @printf("           LM: m %.3f, sigma %.3f, eps %.1f, lambda_r %.2f, eps_HB %.0f, K %.4g | CA: m %.3f, sigma %.3f, eps %.1f, lambda_r %.2f, eps_HB %.0f, K %.4g\n",
            b.z[1], b.z[2], b.z[3], b.z[4], b.z[5], exp(b.z[6]), b.z[7], b.z[8], b.z[9], b.z[10], b.z[11], exp(b.z[12]))
end
open(csv("typical_sets.csv"), "w") do io
    println(io, "# sets of tools/typical_assoc.jl: per variant, the eligible point of lowest S_kappa within S_ref (tolerance 1) and within the second tolerance (2); ",
            "B8: the density refit of D and E with eps_HB up to 8000 K")
    println(io, "# kappa_T criterion of the manuscript: within 1 % at every point of Bergua et al. (RDkT_maxabs <= 1)")
    println(io, "name,variant,tolerance,source,start,w,", EVAL_HDR, ",", join(ZNAMES, ","))
    for c in cands
        @printf(io, "%s,%s,%d,%s,%d,%.4g,%s,%s\n", c.name, c.v, c.tol, c.p.src, c.p.start, c.p.w, evline(c.p.e), join([@sprintf("%.10g", x) for x in c.p.z], ","))
    end
    for r in b8
        @printf(io, "B8_%s,B8,%d,refit,0,NaN,%s,%s\n", r.g, r.e1.eligible1 ? 1 : 2, evline(r.e1), join([@sprintf("%.10g", x) for x in r.z], ","))
    end
end
println("\n", now(), "  written: CSV/typical_fits.csv, CSV/typical_eval.csv, CSV/typical_refine.csv, CSV/typical_sets.csv")
