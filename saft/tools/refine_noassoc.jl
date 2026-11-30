# SEARCH WITHOUT ASSOCIATION (group 11 of ../TODO.md): can a parameter set without association (epsilon_HB = 0 for both
# species) meet every criterion of the framework?
#
# Group 0 is the best of the 64 fits without association of PE_bin_density.jl (CSV/fits_ref_noassoc.csv).
# The 64 fits were fitted to the density only, and only group 0 was evaluated
# against the criteria (tools/parameter_sets.jl). This script
#   1. evaluates all 64 fits with eval_point (bin_eval.jl), as the scan was evaluated: density, eligibility (sigma,
#      epsilon and lambda_r inside their bounds; one stable liquid at the 22 density points), kappa_T against Bergua
#      et al. (2022);
#   2. refines toward kappa_T with the continuation of choose_bin.jl: minimize S_kappa + (w/S_tol2) S, with w lowered
#      from 10 to 0.001, each step starting from the last; the steps stop when S leaves the second tolerance or when
#      the rms of ln(kappa_T ratio) falls below 0.1 %. Here epsilon_HB = 0: only m, sigma, epsilon and lambda_r of both
#      species move (8 parameters), and X = 1 needs no class penalty. As in choose_bin.jl, the single liquid is checked
#      at every step, not fitted;
#   3. evaluates every start and every step with eval_point.
# Starts:
#   - group 0 (start 1 of CSV/fits_ref_noassoc.csv);
#   - the three other fits of lowest S_kappa (choose_bin.jl also starts from the lowest S_kappa; eligibility is not
#     required here), each farther than 5 % of the range of some parameter from
#     the starts already taken;
#   - the eligible fits;
#   - groups A and A2 (CSV/parameter_sets.csv; class X >= 0.99) with the association switched off
#     (epsilon_HB = 0, lnK = 0), as they are and after a density refit of the 8 parameters (stage 2 of
#     PE_bin_density.jl, up to 1000 iterations). The continuations of the starts outside the second tolerance
#     start with the weights 300, 100 and 30, and stop if S is still outside the second tolerance after them.
# A set meets every criterion when it lies within the second tolerance, is eligible and has kappa_T within 1 % at every
# point (as tools/parameter_sets.jl). The vapor pressure, a flag only, is computed for the sets that meet every criterion.
#
# Run from this folder (after tools/parameter_sets.jl):
#   julia -t 8 --project=julia_env tools/refine_noassoc.jl > logs/refine_noassoc.log
# Writes CSV/fits_ref_noassoc_eval.csv (the 64 fits) and CSV/refine_noassoc.csv (every start and step).
include(joinpath(@__DIR__, "..", "bin_common.jl"))
include(joinpath(@__DIR__, "..", "bin_eval.jl"))
using Printf, Dates, Statistics

const HERE = normpath(joinpath(@__DIR__, ".."))
println("================ SEARCH WITHOUT ASSOCIATION: saft (p03-viscosity) ================")
println(now(), "  Clapeyron ", pkgversion(Clapeyron), "; threads: ", Threads.nthreads())
ok_all = true
check(ok, what) = (global ok_all &= ok; println(ok ? "  ok       " : "  PROBLEM  ", what); ok)
csv(f) = joinpath(HERE, "CSV", f)
T_START = time()

data = load_density()
tmpl = make_template()
B    = load_bergua()
jb   = joback_ideal()
D    = load_dietz()
S_ref, S_tol2 = S_tolerances()
TOL2 = S_tol2 / S_ref
lo, hi = [BOUNDS_LO; BOUNDS_LO], [BOUNDS_HI; BOUNDS_HI]
nB = sum(b -> length(b.T), B)
const FREE = [1, 2, 3, 4, 7, 8, 9, 10]          # m, sigma, epsilon, lambda_r of LM and CA; epsilon_HB and lnK stay 0
const FIXED = [5, 6, 11, 12]
@printf("S_ref = %.6e (Phi_rho,ref); second tolerance %.2f S_ref; kappa_T at %d points\n", S_ref, TOL2, nB)

# the kappa_T tolerance at every point: expanded uncertainty + sample difference (as choose_bin.jl, parameter_sets.jl)
sd = read_table(csv("sample_difference.csv"))
dk = Dict(zip(column(sd, "LMCA"; T = String), column(sd, "dkappaT_rel_pct")))
tolk = [100 .* b.UkT ./ b.kT .+ dk[b.label] for b in B]

# the criteria, from an eval_point result
maxrd(e) = maximum(maximum(abs, r) for r in e.rdkT)
within1(e) = all(all(abs.(r) .<= 1) for r in e.rdkT)
withintol(e) = all(all(abs.(r) .<= t) for (r, t) in zip(e.rdkT, tolk))
inref(e) = e.S / S_ref <= 1 + 1e-6       # group 0 is S_ref itself, printed with 8 digits (as parameter_sets.jl)
liquid_ok(e) = isempty(e.bound_core) && e.stable == :stable && e.finite_props     # eligible apart from the density
meets(e) = e.eligible2 && within1(e)    # eligible2: within the second tolerance and eligible
function failed(e)
    v = String[]
    e.eq2 || push!(v, "Phi_rho above the second tolerance")
    isempty(e.bound_core) || push!(v, "at a bound (" * e.bound_core * ")")
    e.stable == :stable || push!(v, e.stable == :unstable_liquid ? "second liquid" : string(e.stable))
    within1(e) || push!(v, @sprintf("kappa_T outside 1 %% (largest |RD| %.1f %%)", maxrd(e)))
    return isempty(v) ? "none" : join(v, " | ")
end

# ---- 1. the 64 fits without association
println("\n1. The 64 fits without association (CSV/fits_ref_noassoc.csv)")
ref = read_table(csv("fits_ref_noassoc.csv"))
rstart = column(ref, "start"; T = String)
rS = column(ref, "S")
Zr = [parse.(Float64, [r[findfirst(==(n), ref[1])] for n in ZNAMES]) for r in ref[2]]
check(length(Zr) == 64 && all(z -> all(z[FIXED] .== 0), Zr), "64 fits, all with epsilon_HB = 0 and lnK = 0 for both species")
evr = Vector{Any}(undef, length(Zr))
t0 = time()
Threads.@threads :dynamic for k in eachindex(Zr)
    evr[k] = eval_point(tmpl, Zr[k], data, B, jb, S_ref, S_tol2)
end
@printf("evaluated in %.1f min\n", (time() - t0) / 60)
dS = maximum(abs(evr[k].S / rS[k] - 1) for k in eachindex(Zr))
check(dS < 1e-5, @sprintf("each fit reproduces its S in fits_ref_noassoc.csv (largest relative difference %.1e)", dS))
check(all(e -> e.Xall == 1.0, evr), "X = 1 at every site for every fit")
ps = read_table(csv("parameter_sets.csv"))
pg = column(ps, "group"; T = String)
pcell(n, g) = ps[2][findfirst(==(g), pg)][findfirst(==(n), ps[1])]
k0 = argmin(rS)
e0 = evr[k0]
d0 = max(abs(mean(e0.rdkT[1]) - parse(Float64, pcell("RDkT_mean_1_1", "0"))),
         abs(mean(e0.rdkT[2]) - parse(Float64, pcell("RDkT_mean_1_2", "0"))))
check(rstart[k0] == "1" && d0 < 1e-3,
      @sprintf("group 0 is fit 1 and reproduces the mean RD of kappa_T in parameter_sets.csv (largest difference %.1e pp)", d0))

open(csv("fits_ref_noassoc_eval.csv"), "w") do io
    println(io, "# the 64 fits without association of PE_bin_density.jl evaluated with eval_point by tools/refine_noassoc.jl on ",
            Dates.today(), "; S = Phi_rho; meets_all_criteria: within the second tolerance, eligible, kappa_T within 1 % at every point")
    println(io, "start,S_over_S_ref,AARD_rho_pct,within_S_ref,within_tol2,bound_core,stable,tpd_min,tpd_T_K,tpd_mixture,",
            "tpd_x_LM_trial,eligible_tol2,m_LM,m_CA,lambda_r_LM,lambda_r_CA,m_mean_1_1,S_kappa,RDkT_mean_1_1,RDkT_mean_1_2,",
            "RDkT_maxabs,kappaT_within_1pct,kappaT_within_tol,RDCp_mean_1_1,RDCp_mean_1_2,meets_all_criteria,criteria_failed")
    for k in eachindex(Zr)
        e, z = evr[k], Zr[k]
        @printf(io, "%s,%.6f,%.5f,%s,%s,%s,%s,%.4g,%.2f,%s,%.4g,%s,%.6f,%.6f,%.6f,%.6f,%.6f,%.6e,%.4f,%.4f,%.4f,%s,%s,%.4f,%.4f,%s,%s\n",
                rstart[k], e.S / S_ref, e.AARD, inref(e), e.eq2, e.bound_core, string(e.stable), e.stab.tpd, e.stab.T,
                e.stab.mix, e.stab.xw, e.eligible2, z[1], z[7], z[4], z[10], 0.5 * (z[1] + z[7]), e.S_kappa,
                mean(e.rdkT[1]), mean(e.rdkT[2]), maxrd(e), within1(e), withintol(e), mean(e.rdcp[1]), mean(e.rdcp[2]),
                meets(e), failed(e))
    end
end
mk = [0.5 * (mean(e.rdkT[1]) + mean(e.rdkT[2])) for e in evr]
mm = [0.5 * (z[1] + z[7]) for z in Zr]
println("within S_ref: ", count(inref, evr), "; within the second tolerance: ", count(e -> e.eq2, evr), " of ", length(evr))
println("sigma, epsilon or lambda_r at a bound: ", count(e -> !isempty(e.bound_core), evr), "; a second liquid: ",
        count(e -> e.stable == :unstable_liquid, evr), "; eligible (second tolerance): ", count(e -> e.eligible2, evr))
println("kappa_T within 1 % at every point: ", count(within1, evr), "; meet every criterion: ", count(meets, evr))
@printf("mean RD of kappa_T (mean of 1:1 and 1:2): %.1f to %.1f %% (median %.1f %%); correlation with the mean m of 1:1: %.2f\n",
        extrema(mk)..., median(mk), cor(mk, mm))
for k in findall(e -> e.eligible2, evr)
    @printf("eligible: fit %s, S/S_ref %.3f, m %.2f (LM) and %.2f (CA), kappa_T mean RD %.1f / %.1f %%\n", rstart[k],
            evr[k].S / S_ref, Zr[k][1], Zr[k][7], mean(evr[k].rdkT[1]), mean(evr[k].rdkT[2]))
end
flush(stdout)

# ---- 2. the starts
println("\n2. Starts")
far(a, b) = maximum(abs.(a .- b) ./ (hi .- lo)) > 0.05
starts = Tuple{String,Vector{Float64}}[("group 0 (fit 1)", Zr[k0])]
Skr = [isfinite(e.S_kappa) ? e.S_kappa : Inf for e in evr]
nlow = 0
for k in sortperm(Skr)
    nlow >= 3 && break
    k == k0 && continue
    all(s -> far(Zr[k], s[2]), starts) || continue
    push!(starts, ("fit " * rstart[k] * " (low S_kappa)", Zr[k]))
    global nlow += 1
end
for k in findall(e -> e.eligible2, evr)
    any(s -> s[2] == Zr[k], starts) && continue
    push!(starts, ("fit " * rstart[k] * " (eligible)", Zr[k]))
end
zgroup(g) = parse.(Float64, [pcell(n, g) for n in ZNAMES])
function assoc_off(z)
    zo = copy(z)
    zo[FIXED] .= 0.0
    return zo
end
offs = [(g, assoc_off(zgroup(g))) for g in ("A2", "A")]
refits = Vector{Any}(undef, length(offs))
Threads.@threads :dynamic for j in eachindex(offs)
    t1 = time()
    zr, Sr, it, st = lm_fit(x -> residuals(tmpl, x, data), offs[j][2], lo, hi, FREE; maxit = 1000)
    refits[j] = (z = zr, S = Sr, it = it, status = st, secs = time() - t1)
end
for (j, (g, zo)) in enumerate(offs)
    @printf("density refit of %s without association: S/S_ref %.4f -> %.4f, %d iterations, %s, %.0f s\n", g,
            sum(abs2, residuals(tmpl, zo, data)) / S_ref, refits[j].S / S_ref, refits[j].it, refits[j].status, refits[j].secs)
    push!(starts, (g * " association off", zo))
    push!(starts, (g * " association off + density refit", refits[j].z))
end
for (j, s) in enumerate(starts)
    println("  ", j, ". ", s[1])
end
flush(stdout)

# ---- 3. the continuations (choose_bin.jl, without the class penalty)
const W_SEQ = (10.0, 3.0, 1.0, 0.3, 0.1, 0.03, 0.01, 0.003, 0.001)   # as choose_bin.jl
const W_PRE = (300.0, 100.0, 30.0)                                   # first, for starts outside the second tolerance
const SK_STOP = 1e-6                                                 # rms of ln(kappa_T ratio) below 0.1 %
const MAXIT = 200                                                    # per step, as choose_bin.jl
function kappa_liq(m, p, T, x)
    V = vliq(m, p, T, x)
    isfinite(V) || return V
    return CL.VT_isothermal_compressibility(m, V, T, x)
end
function refine_residuals(z, w)
    T = eltype(z)
    try
        m = model_at(tmpl, z)
        rd = residuals(tmpl, z, data)                        # weighted: sum(rd²) = S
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
function refine_path(z0)
    outside = sum(abs2, residuals(tmpl, z0, data)) > S_tol2
    W = outside ? (W_PRE..., W_SEQ...) : W_SEQ
    inside = !outside
    z = copy(z0)
    path = Any[]
    for w in W
        zr, _, its, status = lm_fit(x -> refine_residuals(x, w), z, lo, hi, FREE; maxit = MAXIT)
        status == :infeasible && break
        S = sum(abs2, residuals(tmpl, zr, data))
        Sk = sum(abs2, refine_residuals(zr, w)[1:nB])
        push!(path, (w = w, z = zr, S = S, Sk = Sk, its = its, status = status))
        S <= S_tol2 && (inside = true)
        inside && S > S_tol2 && break                  # leaving the second tolerance: a lower weight only lets S grow
        !inside && w == W_PRE[end] && break            # the start never reached the second tolerance
        Sk < SK_STOP && break                          # kappa_T reproduced well inside its uncertainty
        z = zr
    end
    return path
end
println("\n3. Continuations: weights ", join(W_SEQ, ", "), " (", join(W_PRE, ", "), " first for starts outside the second tolerance)")
paths = Vector{Any}(undef, length(starts))
t0 = time()
Threads.@threads :dynamic for j in eachindex(starts)
    t1 = time()
    paths[j] = try
        refine_path(starts[j][2])
    catch err
        println("  continuation $j failed: ", first(sprint(showerror, err), 200))
        Any[]
    end
    @printf("  continuation %d (%s): %d steps, S/S_ref %s, %.0f s\n", j, starts[j][1], length(paths[j]),
            join([@sprintf("%.2f", p.S / S_ref) for p in paths[j]], " "), time() - t1)
    flush(stdout)
end
@printf("continuations done in %.1f min\n", (time() - t0) / 60)

# ---- 4. every start and every step, evaluated with eval_point
rows = Any[]
for j in eachindex(starts)
    push!(rows, (job = j, label = starts[j][1], step = 0, w = NaN, its = 0, status = :start, z = starts[j][2], S = NaN, Sk = NaN))
    for (i, p) in enumerate(paths[j])
        push!(rows, (job = j, label = starts[j][1], step = i, w = p.w, its = p.its, status = p.status, z = p.z, S = p.S, Sk = p.Sk))
    end
end
evs = Vector{Any}(undef, length(rows))
t0 = time()
Threads.@threads :dynamic for k in eachindex(rows)
    evs[k] = try
        eval_point(tmpl, rows[k].z, data, B, jb, S_ref, S_tol2)
    catch
        nothing
    end
end
@printf("\n4. %d sets evaluated in %.1f min\n", length(rows), (time() - t0) / 60)
println("Checks:")
check(all(!isnothing, evs), "every set evaluated")
okk = findall(!isnothing, evs)
check(all(k -> all(rows[k].z[FIXED] .== 0), okk), "epsilon_HB = 0 and lnK = 0 for both species at every set")
check(all(k -> evs[k].Xall == 1.0, okk), "X = 1 at every site for every set")
st_ = filter(k -> rows[k].step > 0, okk)
dSp = isempty(st_) ? 0.0 : maximum(abs(evs[k].S / rows[k].S - 1) for k in st_)
check(dSp < 1e-9, @sprintf("eval_point reproduces S of every step (largest relative difference %.1e)", dSp))
dSk = isempty(st_) ? 0.0 : maximum(abs(evs[k].S_kappa / rows[k].Sk - 1) for k in st_)
check(dSk < 1e-6, @sprintf("eval_point reproduces S_kappa of the fit at every step (largest relative difference %.1e)", dSk))

open(csv("refine_noassoc.csv"), "w") do io
    println(io, "# search without association of tools/refine_noassoc.jl on ", Dates.today(),
            ": continuation of choose_bin.jl with epsilon_HB = 0 (8 parameters); step 0 is the start; S = Phi_rho; ",
            "meets_all_criteria: within the second tolerance, eligible, kappa_T within 1 % at every point")
    println(io, "job,start_label,step,w,iterations,status,S_over_S_ref,AARD_rho_pct,within_S_ref,within_tol2,bound_core,",
            "stable,tpd_min,tpd_T_K,tpd_mixture,tpd_x_LM_trial,eligible_tol2,S_kappa,RDkT_mean_1_1,RDkT_mean_1_2,",
            "RDkT_maxabs,kappaT_within_1pct,kappaT_within_tol,RDCp_mean_1_1,RDCp_mean_1_2,meets_all_criteria,",
            "criteria_failed,", join(ZNAMES, ","))
    for k in okk
        r, e = rows[k], evs[k]
        @printf(io, "%d,%s,%d,%s,%d,%s,%.6f,%.5f,%s,%s,%s,%s,%.4g,%.2f,%s,%.4g,%s,%.6e,%.4f,%.4f,%.4f,%s,%s,%.4f,%.4f,%s,%s,%s\n",
                r.job, r.label, r.step, r.step == 0 ? "" : @sprintf("%g", r.w), r.its, string(r.status), e.S / S_ref,
                e.AARD, inref(e), e.eq2, e.bound_core, string(e.stable), e.stab.tpd, e.stab.T, e.stab.mix, e.stab.xw,
                e.eligible2, e.S_kappa, mean(e.rdkT[1]), mean(e.rdkT[2]), maxrd(e), within1(e), withintol(e),
                mean(e.rdcp[1]), mean(e.rdcp[2]), meets(e), failed(e), join([@sprintf("%.10g", v) for v in r.z], ","))
    end
end

# ---- 5. summary
println("\n5. Every start (step 0) and step: weight, iterations, S/S_ref, core bound, liquid, kappa_T mean RD 1:1 / 1:2, ",
        "largest |RD|, C_p,m mean RD 1:1 / 1:2")
for j in eachindex(starts)
    println("  ", j, ". ", starts[j][1])
    for k in filter(k -> rows[k].job == j, okk)
        r, e = rows[k], evs[k]
        @printf("    %2d  w %-6s %4d it %-9s S/S_ref %7.3f  %-12s %-16s kT %6.1f %6.1f  max %5.1f  Cp %6.1f %6.1f  %s\n",
                r.step, r.step == 0 ? "-" : @sprintf("%g", r.w), r.its, string(r.status), e.S / S_ref,
                isempty(e.bound_core) ? "-" : e.bound_core, string(e.stable), mean(e.rdkT[1]), mean(e.rdkT[2]), maxrd(e),
                mean(e.rdcp[1]), mean(e.rdcp[2]), meets(e) ? "MEETS EVERY CRITERION" : "")
    end
end
E = evs[okk]
nm = count(meets, E)
println("\nSets evaluated: ", length(E), " (", length(starts), " starts, ", length(E) - length(starts), " steps)")
println("Meet every criterion: ", nm)
A1 = filter(e -> e.eligible2, E)                    # density and one liquid
A2s = filter(e -> e.eq2 && within1(e), E)            # density and kappa_T
A3 = filter(e -> liquid_ok(e) && within1(e), E)     # one liquid and kappa_T
@printf("Within the second tolerance and eligible: %d; smallest largest |RD| of kappa_T among them: %s\n", length(A1),
        isempty(A1) ? "-" : @sprintf("%.1f %%", minimum(maxrd, A1)))
@printf("Within the second tolerance with kappa_T within 1 %%: %d; with one liquid: %d; with sigma, epsilon or lambda_r at a bound: %d\n",
        length(A2s), count(e -> e.stable == :stable, A2s), count(e -> !isempty(e.bound_core), A2s))
@printf("Eligible apart from the density, with kappa_T within 1 %%: %d; lowest S/S_ref among them: %s\n", length(A3),
        isempty(A3) ? "-" : @sprintf("%.2f", minimum(e -> e.S, A3) / S_ref))
@printf("Lowest S/S_ref of all sets: %.3f\n", minimum(e -> e.S, E) / S_ref)
println("Within S_ref: ", count(inref, E), "; of them eligible: ", count(e -> inref(e) && liquid_ok(e), E),
        "; with kappa_T within 1 %: ", count(e -> inref(e) && within1(e), E))

# the two sets of lowest S_kappa: among those that meet every criterion, and within S_ref
function describe(k, title)
    r, e = rows[k], evs[k]
    println("\n", title, ": ", r.label, ", step ", r.step)
    @printf("  S/S_ref %.4f (AARD %.4f %%); %s; %s, smallest tangent-plane distance %.3g (%s, %.2f K, trial x_LM %.3g)\n",
            e.S / S_ref, e.AARD, isempty(e.bound_core) ? "sigma, epsilon and lambda_r inside their bounds" :
            "at a bound: " * e.bound_core, string(e.stable), e.stab.tpd, e.stab.mix, e.stab.T, e.stab.xw)
    @printf("  kappa_T mean RD %.2f / %.2f %%, largest |RD| %.2f %%; C_p,m mean RD %.1f / %.1f %%; S_kappa %.3e\n",
            mean(e.rdkT[1]), mean(e.rdkT[2]), maxrd(e), mean(e.rdcp[1]), mean(e.rdcp[2]), e.S_kappa)
    println("  ", join([@sprintf("%s %.5g", n, v) for (n, v) in zip(ZNAMES, r.z)], ", "))
end
km = filter(k -> meets(evs[k]), okk)
isempty(km) || describe(km[argmin([evs[k].S_kappa for k in km])], "Lowest S_kappa among the sets that meet every criterion")
kr = filter(k -> inref(evs[k]), okk)
isempty(kr) || describe(kr[argmin([evs[k].S_kappa for k in kr])], "Lowest S_kappa within S_ref")
println("\nGroup A2 (CSV/parameter_sets.csv), for comparison: ",
        join([@sprintf("%s %.5g", n, v) for (n, v) in zip(ZNAMES, zgroup("A2"))], ", "))

# the vapor pressure of the sets that meet every criterion (flag only, as tools/parameter_sets.jl)
const R_GAS = 8.314462618
const BAND = (0.8, 2.0)
iT = findall(t -> t >= 330, D.T)
function psat_flag(m)
    ps = psat_point(m, D.T)
    ok = all(isfinite, ps.p)
    ratio, rLM = ps.p ./ D.p, ps.pLM ./ D.pLM
    agree = ok && all(BAND[1] .<= ratio[iT] .<= BAND[2]) && all(BAND[1] .<= rLM[iT] .<= BAND[2])
    return (ratio = ratio, agree = agree)
end
if nm > 0
    println("\nVapor pressure of the sets that meet every criterion (flag only; ratio to Dietz et al. at ",
            join([@sprintf("%.0f", t) for t in D.T], ", "), " K):")
    for k in filter(k -> meets(evs[k]), okk)
        pf = psat_flag(model_at(tmpl, rows[k].z))
        @printf("  %s, step %d: %s; agrees: %s\n", rows[k].label, rows[k].step, join([@sprintf("%.2f", x) for x in pf.ratio], " "), pf.agree)
    end
end

@printf("\nTotal %.1f min\n", (time() - T_START) / 60)
println(ok_all ? "All checks passed" : "Some checks FAILED")
