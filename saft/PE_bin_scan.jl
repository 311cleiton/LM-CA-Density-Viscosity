# SCAN OF THE DENSITY-EQUIVALENT SETS of the binary model L-menthol (LM) + decanoic acid (CA) of bin_common.jl: group 3
# of reports/2026-11-17-TODO-refit-LM-CA-1-1-and-1-2.md, with the design of reports/2026-11-10-TODO-SAFTVRMie-map-Bergua-2022.md,
# Section 4.3 (decision 9). Free fits of all 12 parameters to our densities of LM:CA 1:1 and 1:2 together, from
# Latin-hypercube starts within the bounds, with the two
# stages of PE_bin_density.jl: sigma and epsilon of both species with the other parameters at their drawn values,
# then all 12.
#
# Each fit is appended to the output file as soon as it ends, so an interrupted run resumes where it stopped: the draws
# depend only on the seed and on n_starts, and the starts already in the file are skipped.
#
# The density tolerances: S_ref, the best of the 64 fits without association of PE_bin_density.jl (CSV/fits_ref_noassoc.csv), and
# the second tolerance S_repeat(data) of bin_common.jl, the repeatability of the density meter at every point.
# The file also holds, for each fit, the objective after 50, 100, 200, 300, 500 and 700 iterations of stage 2, and the
# first iteration at which each tolerance was reached. The optional trace file holds the objective after every
# iteration (for a pilot run).
#
# Run from this folder, with threads (the starts share out over them):
#   julia -t 8 --project=julia_env PE_bin_scan.jl [n_starts=2048] [maxit2=1000] [out=CSV/scan_fits.csv] [seed=7] [trace_file]
# The properties of the points are computed by eval_scan.jl.

include(joinpath(@__DIR__, "bin_common.jl"))
using Dates

# -------------------------
# INPUT
# -------------------------
n_starts   = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 2048
maxit2     = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 1000
out        = length(ARGS) >= 3 ? ARGS[3] : joinpath(@__DIR__, "CSV", "scan_fits.csv")
seed       = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 7
trace_file = length(ARGS) >= 5 ? ARGS[5] : ""
maxit1     = 200                                            # iterations of stage 1
lo, hi     = [BOUNDS_LO; BOUNDS_LO], [BOUNDS_HI; BOUNDS_HI]
CHECK_IT   = (50, 100, 200, 300, 500, 700)                  # iterations of stage 2 at which S is recorded

data  = load_density()
tmpl  = make_template()
npts  = sum(d -> length(d.T), data)
S_ref = minimum(filter(isfinite, column(read_table(joinpath(@__DIR__, "CSV", "fits_ref_noassoc.csv")), "S")))
TOL2  = S_repeat(data) / S_ref                              # second density tolerance, in units of S_ref
println(now(), "  threads: ", Threads.nthreads(), "; starts: ", n_starts, "; maxit of stage 2: ", maxit2, "; seed: ", seed)
@printf("S_ref = %.4e; second tolerance %.2f S_ref = %.4e\n", S_ref, TOL2, TOL2 * S_ref)
println("output: ", normpath(out)); flush(stdout)

# -------------------------
# FITS
# -------------------------
function draws(rng, n)
    U = lhs(rng, n, 12)
    Z = [lo[k] + U[s, k] * (hi[k] - lo[k]) for s in 1:n, k in 1:12]
    for s in 1:n, i in 1:2
        Z[s, 6(i-1)+2] = start_sigma(Z[s, 6(i-1)+1], i)       # sigma from m: the molecular volume of the start
    end
    return Z
end

# one start: stage 1 (sigma and epsilon of both species, three starting epsilons in turn), then all 12 parameters
function fit_start(z0)
    t0 = time()
    best = (z = z0, S = Inf)
    for f in (1.0, 0.75, 1.35)
        z = copy(z0)
        for i in 1:2
            z[6(i-1)+3] = start_eps(z[6(i-1)+1], z[6(i-1)+4], f)
        end
        z1, S1, _, _ = lm_fit(x -> residuals(tmpl, x, data), z, lo, hi, [2, 3, 8, 9]; maxit = maxit1)
        if isfinite(S1)
            best = (z = z1, S = S1)
            break
        end
    end
    isfinite(best.S) || return (z = z0, S1 = Inf, S = Inf, it = 0, status = :infeasible, trace = Float64[], secs = time() - t0)
    tr = Float64[]
    z, S, it, st = lm_fit(x -> residuals(tmpl, x, data), best.z, lo, hi, collect(1:12); maxit = maxit2, trace = tr)
    return (z = z, S1 = best.S, S = S, it = it, status = st, trace = tr, secs = time() - t0)
end

S_at(tr, k) = isempty(tr) ? NaN : tr[min(k + 1, length(tr))]          # S after iteration k (constant once stopped)
first_it(tr, S) = (k = findfirst(<=(S), tr); k === nothing ? -1 : k - 1)
fmt(v) = join([@sprintf("%.10g", x) for x in v], ",")

# -------------------------
# RUN (resumes an interrupted run)
# -------------------------
header = "start,S,S_over_S_ref,S_stage1,AARD_pct," * aard_header(data) * "," * join(ZNAMES, ",") *
         ",iterations,status,at_bound,seconds," * join(["S_it$k" for k in CHECK_IT], ",") * ",it_S_ref,it_tol2"
done = Set{Int}()
if isfile(out)
    tab = read_table(out)
    first(tab) == split(header, ",") || error("$out exists with another header; remove it or choose another output")
    union!(done, column(tab, "start"; T = Int))
end
Z = draws(MersenneTwister(seed), n_starts)
todo = [s for s in 1:n_starts if !(s in done)]
println(length(done), " starts already in the file; ", length(todo), " to run"); flush(stdout)

io = open(out, "a")
isempty(done) && (println(io, header); flush(io))
tio = isempty(trace_file) ? nothing : open(trace_file, "a")
lk = ReentrantLock()
ndone, neq, neq2 = Threads.Atomic{Int}(0), Threads.Atomic{Int}(0), Threads.Atomic{Int}(0)
t0 = time()
Threads.@threads :dynamic for s in todo
    f = fit_start(Z[s, :])
    r = isfinite(f.S) ? residuals_rel(tmpl, f.z, data) : fill(NaN, npts)
    a = Float64[]
    k = 0
    for d in data
        n = length(d.T)
        push!(a, 100 * sum(abs, r[k+1:k+n]) / n)
        k += n
    end
    line = @sprintf("%d,%.6e,%.5f,%.6e,%.5f,%s,%s,%d,%s,%s,%.1f,%s,%d,%d", s, f.S, f.S / S_ref, f.S1, 100 * sum(abs, r) / npts,
                    fmt(a), fmt(f.z), f.it, f.status, at_bound(f.z, lo, hi, 1:12), f.secs,
                    join([@sprintf("%.6e", S_at(f.trace, c)) for c in CHECK_IT], ","), first_it(f.trace, S_ref),
                    first_it(f.trace, TOL2 * S_ref))
    f.S <= S_ref && Threads.atomic_add!(neq, 1)
    f.S <= TOL2 * S_ref && Threads.atomic_add!(neq2, 1)
    lock(lk) do
        println(io, line); flush(io)
        if tio !== nothing
            println(tio, s, ",", join([@sprintf("%.6e", x) for x in f.trace], ",")); flush(tio)
        end
    end
    nd = Threads.atomic_add!(ndone, 1) + 1
    if nd % 32 == 0 || nd == length(todo)
        el = (time() - t0) / 60
        @printf("%s  %d of %d fits, %.1f min, about %.0f min to go; S <= S_ref: %d, S <= %.2f S_ref: %d\n", Dates.format(now(), "HH:MM"),
                nd, length(todo), el, el / nd * (length(todo) - nd), neq[], TOL2, neq2[])
        flush(stdout)
    end
end
close(io)
tio === nothing || close(tio)
println(now(), "  done")
