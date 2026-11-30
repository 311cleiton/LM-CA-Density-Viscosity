# DENSITY-ONLY ESTIMATION of the binary model L-menthol (LM) + decanoic acid (CA) of bin_common.jl: group 2 of
# reports/2026-11-17-TODO-refit-LM-CA-1-1-and-1-2.md, with the method of task 1 of reports/2026-11-10-TODO-SAFTVRMie-map-Bergua-2022.md.
# The fits use only our densities of LM:CA 1:1 and 1:2 together (data/density/raw-rho-data.csv), each mixture weighing the
# same in the objective.
#   1. Reference without association: epsilon_HB = 0 for both species, and m, sigma, epsilon and lambda_r of each
#      species fitted (8 parameters) from n_ref Latin-hypercube starts. Its lowest objective S_ref is the density
#      tolerance: a parameter set is density-equivalent when S <= S_ref (decision 4 of the to-do).
#   2. All 12 parameters fitted from n_starts Latin-hypercube starts, in two stages: sigma and epsilon of both species
#      with the other parameters at their drawn values, then all 12.
#   3. Singular values of the Jacobian of the relative density deviations with respect to the logarithms of the
#      parameters, at every 12-parameter fit within the tolerance: how many combinations the densities determine. A
#      combination counts as determined when its singular value exceeds the rms deviation of the fit, that is, when a
#      relative change of 1 along it changes the deviations by more than the noise of the fit (as in case 2 of the
#      pseudo-component work).
#   The time of each fit is recorded.
#
# Run from this folder, with threads (the starts share out over them):
#   julia -t 8 --project=julia_env PE_bin_density.jl [n_starts] [n_ref]
# Writes (rewritten on every run) CSV/fits_ref_noassoc.csv, CSV/fits_12param.csv, CSV/svd_12param.csv and
# CSV/svd_vectors_best.csv.

include(joinpath(@__DIR__, "bin_common.jl"))
using Random
using Dates
println(now(), "  threads: ", Threads.nthreads()); flush(stdout)

# -------------------------
# INPUT
# -------------------------
n_starts = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 128    # 12-parameter fits
n_ref    = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 64     # fits without association
seed     = 1                                                # Latin-hypercube draws (Random.MersenneTwister)
lo, hi   = [BOUNDS_LO; BOUNDS_LO], [BOUNDS_HI; BOUNDS_HI]    # bounds of bin_common.jl, for both species
maxit1, maxit2 = 200, 1000                                  # iterations of stage 1 and stage 2 (lm_fit also stops
                                                            # when S falls by less than 1e-6 over 25 iterations)
T_X, x_X = 298.15, [0.5, 0.5]                               # nonbonded fractions: LM:CA 1:1 at 298.15 K and 1 bar
out_dir = joinpath(@__DIR__, "CSV")

# -------------------------
# DATA AND MODEL
# -------------------------
data = load_density()
tmpl = make_template()
npts = sum(d -> length(d.T), data)
for d in data
    @printf("%-16s %-12s x_LM = %.4f  %2d points  %.2f-%.2f K  %.2f-%.2f kg/m³  M = %.4f g/mol\n", d.name, d.label,
            d.x[1], length(d.T), extrema(d.T)..., extrema(d.rho)..., 1e3 * d.M)
end

# -------------------------
# HELPERS
# -------------------------
function aard_by_mix(r)
    out, k = Float64[], 0
    for d in data
        n = length(d.T)
        push!(out, 100 * sum(abs, r[k+1:k+n]) / n)
        k += n
    end
    return out
end

# one start: stage 1 (sigma and epsilon of both species), then all parameters in `free`
function fit_start(z0, free; maxit1 = maxit1, maxit2 = maxit2)
    t0 = time()
    best = (z = z0, S = Inf, it = 0, status = :infeasible)
    for f in (1.0, 0.75, 1.35)                               # starting epsilon, then two fallbacks
        z = copy(z0)
        for i in 1:2
            z[6(i-1)+3] = start_eps(z[6(i-1)+1], z[6(i-1)+4], f)
        end
        z1, S1, it1, st1 = lm_fit(x -> residuals(tmpl, x, data), z, lo, hi, [2, 3, 8, 9]; maxit = maxit1)
        if isfinite(S1)
            best = (z = z1, S = S1, it = it1, status = st1)
            break
        end
    end
    S1, secs1, z1 = best.S, time() - t0, best.z
    isfinite(S1) || return (z = z0, z1 = z0, S1 = Inf, secs1 = secs1, S = Inf, it = 0, status = :infeasible, secs = secs1)
    z, S, it, st = lm_fit(x -> residuals(tmpl, x, data), best.z, lo, hi, free; maxit = maxit2)
    return (z = z, z1 = z1, S1 = S1, secs1 = secs1, S = S, it = it, status = st, secs = time() - t0)
end

function draws(rng, n; assoc = true)
    U = lhs(rng, n, 12)
    Z = [lo[k] + U[s, k] * (hi[k] - lo[k]) for s in 1:n, k in 1:12]
    for s in 1:n, i in 1:2
        Z[s, 6(i-1)+2] = start_sigma(Z[s, 6(i-1)+1], i)
        assoc || (Z[s, 6(i-1)+5] = 0.0; Z[s, 6(i-1)+6] = 0.0)
    end
    return Z
end

function run_starts(Z, free, label)
    n = size(Z, 1)
    res = Vector{Any}(undef, n)
    done = Threads.Atomic{Int}(0)
    t0 = time()
    Threads.@threads for s in 1:n
        res[s] = fit_start(Z[s, :], free)
        k = Threads.atomic_add!(done, 1) + 1
        (k % max(1, n ÷ 10) == 0 || k == n) && (@printf("  %s: %d of %d fits, %.1f min\n", label, k, n, (time() - t0) / 60); flush(stdout))
    end
    return res
end

fmt(v) = join([@sprintf("%.8g", x) for x in v], ",")

# -------------------------
# 1. REFERENCE WITHOUT ASSOCIATION
# -------------------------
rng = MersenneTwister(seed)
free_ref = [1, 2, 3, 4, 7, 8, 9, 10]
println("\n1. Fits without association (8 parameters), $n_ref starts"); flush(stdout)
Zr = draws(rng, n_ref; assoc = false)
ref = run_starts(Zr, free_ref, "no association")
open(joinpath(out_dir, "fits_ref_noassoc.csv"), "w") do io
    println(io, "start,S,S_stage1,AARD_pct,", aard_header(data), ",", join(ZNAMES, ","), ",iterations,status,at_bound,seconds")
    for (s, f) in enumerate(ref)
        r = isfinite(f.S) ? residuals_rel(tmpl, f.z, data) : fill(NaN, npts)
        a = aard_by_mix(r)
        @printf(io, "%d,%.6e,%.6e,%.5f,%s,%s,%d,%s,%s,%.1f\n", s, f.S, f.S1, 100 * sum(abs, r) / npts, fmt(a), fmt(f.z), f.it,
                f.status, at_bound(f.z, lo, hi, free_ref), f.secs)
    end
end
okr = filter(f -> isfinite(f.S), ref)
iref = argmin([f.S for f in okr])
S_ref = okr[iref].S
r_ref = residuals_rel(tmpl, okr[iref].z, data)
@printf("  finite: %d of %d; S_ref = %.4e (AARD %.4f %%; by mixture %s %%), %d fits within 1 %% of S_ref\n", length(okr), n_ref,
        S_ref, 100 * sum(abs, r_ref) / npts, join([@sprintf("%.4f", a) for a in aard_by_mix(r_ref)], ", "),
        count(f -> f.S <= 1.01 * S_ref, okr))
println("  best: ", join([@sprintf("%s %.4g", ZNAMES[k], okr[iref].z[k]) for k in free_ref], ", "))
flush(stdout)

# -------------------------
# 2. ALL 12 PARAMETERS
# -------------------------
free = collect(1:12)
println("\n2. Fits of all 12 parameters, $n_starts starts"); flush(stdout)
Z = draws(rng, n_starts)
fits = run_starts(Z, free, "12 parameters")
X = Vector{NTuple{3,Float64}}(undef, n_starts)
Threads.@threads for s in 1:n_starts
    X[s] = isfinite(fits[s].S) ? xfrac(tmpl, fits[s].z; T = T_X, x = x_X) : (NaN, NaN, NaN)
end
open(joinpath(out_dir, "fits_12param.csv"), "w") do io
    println(io, "start,S,S_stage1,equivalent,equivalent_stage1,AARD_pct,", aard_header(data), ",", join(ZNAMES, ","),
            ",X_LM,X_CA,X_all,iterations,status,at_bound,seconds,seconds_stage1,", join(ZNAMES .* "_stage1", ","))
    for (s, f) in enumerate(fits)
        r = isfinite(f.S) ? residuals_rel(tmpl, f.z, data) : fill(NaN, npts)
        @printf(io, "%d,%.6e,%.6e,%s,%s,%.5f,%s,%s,%.6f,%.6f,%.6f,%d,%s,%s,%.1f,%.2f,%s\n", s, f.S, f.S1, f.S <= S_ref,
                f.S1 <= S_ref, 100 * sum(abs, r) / npts, fmt(aard_by_mix(r)), fmt(f.z), X[s]..., f.it, f.status,
                at_bound(f.z, lo, hi, free), f.secs, f.secs1, fmt(f.z1))
    end
end
fin = findall(f -> isfinite(f.S), fits)
eqv = filter(s -> fits[s].S <= S_ref, fin)
@printf("  finite: %d of %d; converged: %d; density-equivalent (S <= S_ref): %d; at a bound: %d of them\n", length(fin),
        n_starts, count(s -> fits[s].status == :converged, fin), length(eqv), count(s -> !isempty(at_bound(fits[s].z, lo, hi, free)), eqv))
if !isempty(fin)
    ib = fin[argmin([fits[s].S for s in fin])]
    @printf("  lowest S = %.4e (%.3f S_ref), start %d, X_LM %.3f, X_CA %.3f\n", fits[ib].S, fits[ib].S / S_ref, ib, X[ib][1], X[ib][2])
    println("  best: ", join([@sprintf("%s %.4g", ZNAMES[k], fits[ib].z[k]) for k in 1:12], ", "))
end
if !isempty(eqv)
    println("  ranges over the density-equivalent fits:")
    for k in 1:12
        v = [k in IDX_LNK ? exp(fits[s].z[k]) : fits[s].z[k] for s in eqv]
        @printf("    %-14s %10.4g to %-10.4g%s\n", k in IDX_LNK ? replace(ZNAMES[k], "lnK" => "K") : ZNAMES[k], extrema(v)..., k in IDX_LNK ? " Å³" : "")
    end
    @printf("    %-14s %10.4g to %-10.4g\n    %-14s %10.4g to %-10.4g\n", "X_LM", extrema(X[s][1] for s in eqv)..., "X_CA",
            extrema(X[s][2] for s in eqv)...)
end
flush(stdout)

# -------------------------
# 3. SINGULAR VALUES
# -------------------------
println("\n3. Singular values at the density-equivalent fits"); flush(stdout)
sv = Vector{Any}(undef, length(eqv))
Threads.@threads for q in eachindex(eqv)
    s = eqv[q]
    J = rel_jacobian(tmpl, fits[s].z, data)
    F = svd(J)
    r = residuals_rel(tmpl, fits[s].z, data)
    rms = sqrt(sum(abs2, r) / length(r))
    sv[q] = (start = s, S = fits[s].S, s = F.S, V = F.V, rms = rms, ndet = count(>(rms), F.S))
end
open(joinpath(out_dir, "svd_12param.csv"), "w") do io
    println(io, "start,S,rms_rel_dev,n_determined,", join(["s$k" for k in 1:12], ","))
    for q in sv
        @printf(io, "%d,%.6e,%.6e,%d,%s\n", q.start, q.S, q.rms, q.ndet, fmt(q.s))
    end
end
if !isempty(sv)
    nd = [q.ndet for q in sv]
    println("  combinations determined (singular value > rms deviation): ", join(["$k: $(count(==(k), nd)) fits" for k in sort(unique(nd))], ", "))
    S = reduce(hcat, [q.s for q in sv])
    println("  singular values, median over the fits (min-max):")
    for k in 1:12
        v = sort(S[k, :])
        @printf("    s%-2d %.3e  (%.2e-%.2e)\n", k, v[(length(v)+1)÷2], v[1], v[end])
    end
    @printf("  rms deviation of the fits: %.2e-%.2e\n", extrema(q.rms for q in sv)...)
    qb = sv[argmin([q.S for q in sv])]
    open(joinpath(out_dir, "svd_vectors_best.csv"), "w") do io
        println(io, "# right singular vectors at the density-equivalent fit of lowest S (start $(qb.start)): column k = direction of singular value s_k, in ln(parameter)")
        println(io, "parameter,", join(["v$k" for k in 1:12], ","))
        for k in 1:12
            println(io, ZNAMES[k], ",", fmt(qb.V[k, :]))
        end
        println(io, "singular_value,", fmt(qb.s))
    end
    println("  best fit (start $(qb.start)), the four largest directions (loadings > 0.3):")
    for k in 1:min(4, 12)
        big = [(ZNAMES[j], qb.V[j, k]) for j in 1:12 if abs(qb.V[j, k]) > 0.3]
        @printf("    s%d = %.3e: %s\n", k, qb.s[k], join([@sprintf("%s %+.2f", n, v) for (n, v) in big], ", "))
    end
end
flush(stdout)

println("\n", now(), "  done")
