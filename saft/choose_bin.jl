# CHOICE OF THE PROMISING SETS AND THE CANDIDATES (task 2 of reports/2026-11-10-TODO-SAFTVRMie-map-Bergua-2022.md,
# Section 4.4, decision 10), from the evaluated scan of eval_scan.jl.
#
# 1. Promising sets: the eligible points whose kappa_T deviates from that of Bergua et al. by no more than the kappa_T
#    tolerance at every point of 1:1 and 1:2: the expanded uncertainty of kappa_T plus the effect of the difference
#    between the samples (CSV/sample_difference.csv, read as a temperature offset).
# 2. Refinement (decision 10): in each class of X, from the eligible points of lowest S_kappa (n_ref of them), minimize
#    S_kappa = mean of ln(kappa_T,model/kappa_T,exp)² while the density objective stays within the tolerance and X of
#    all sites in LM:CA 1:1 at 298.15 K stays within the class: a continuation of weighted fits (see refine_path).
#    The density stays the only data of the estimation: kappa_T only chooses among density-equivalent sets.
# 3. Candidates: in each class, the point of lowest S_kappa that is eligible (refined points re-evaluated by eval_point,
#    and the best scan point), within the density tolerance and in its class. Named A to E in the order of the classes
#    (A: weakest association).
# Step 3 is done for the density tolerance S_ref and again for the second tolerance (the repeatability of the density meter); one
# continuation serves both, since S grows along it.
#
# Run from this folder, after eval_scan.jl:
#   julia -t 8 --project=julia_env choose_bin.jl [eval=CSV/scan_eval.csv] [n_ref=4] [maxit=200] [tag]
# Writes CSV/promising.csv, CSV/refine_runs.csv, CSV/candidates.csv and CSV/candidates_props.csv.

include(joinpath(@__DIR__, "bin_common.jl"))
include(joinpath(@__DIR__, "bin_eval.jl"))
using Dates

eval_file = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "CSV", "scan_eval.csv")
n_ref     = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 4
maxit     = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 200
tag       = length(ARGS) >= 4 ? ARGS[4] : ""          # suffix of the output files (for test runs)
MU = 1e4                                       # weight of the class penalty
csv(f) = joinpath(@__DIR__, "CSV", f)
out(f) = csv(replace(f, ".csv" => tag * ".csv"))

data = load_density()
tmpl = make_template()
B    = load_bergua()
jb   = joback_ideal()
S_ref, S_tol2 = S_tolerances()
TOL2 = round(S_tol2 / S_ref; digits = 2)                    # second tolerance in units of S_ref, for the printout
lo, hi = [BOUNDS_LO; BOUNDS_LO], [BOUNDS_HI; BOUNDS_HI]
nB = sum(b -> length(b.T), B)
println(now(), "  threads: ", Threads.nthreads(), "; ", eval_file)

# ---- the kappa_T tolerance at every point: expanded uncertainty + sample difference (read as a temperature offset)
sd = read_table(csv("sample_difference.csv"))
dk = Dict(zip(column(sd, "LMCA"; T = String), column(sd, "dkappaT_rel_pct")))
tolk = [100 .* b.UkT ./ b.kT .+ dk[b.label] for b in B]
@printf("kappa_T tolerance: %s %%\n", join([@sprintf("%s %.2f-%.2f", b.label, extrema(t)...) for (b, t) in zip(B, tolk)], ", "))

# ---- the evaluated scan
tab = read_table(eval_file)
col(n; T = Float64) = column(tab, n; T = T)
st, Sk, Xc = col("start"; T = Int), col("S_kappa"), col("X_class"; T = Int)
el1, el2 = col("eligible"; T = String) .== "true", col("eligible_tol2"; T = String) .== "true"
Z = hcat([col(n) for n in ZNAMES]...)
@printf("points: %d; eligible within S_ref: %d; within %.2f S_ref: %d\n", length(st), count(el1), TOL2, count(el2))

# ---- 1. promising sets: every point within the kappa_T tolerance (needs the full deviations: re-evaluated)
function within_kappa(z)
    m = model_at(tmpl, z)
    for (b, t) in zip(B, tolk)
        pr = bergua_props(m, b, jb)
        all(abs.(100 .* (pr.kT ./ b.kT .- 1)) .<= t) || return false
    end
    return true
end
cand1 = findall(el2)
prom = fill(false, length(st))              # Vector{Bool}: written from several threads
Threads.@threads :dynamic for q in cand1
    prom[q] = within_kappa(Z[q, :])
end
@printf("promising sets among the scan points: %d within S_ref, %d within the second tolerance\n", count(prom .& el1), count(prom .& el2))

# ---- 2. refinement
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
# The refinement minimizes the weighted sum S_kappa + (w/S_tol2) S by Levenberg-Marquardt, with all residuals visible
# to the fit: ln(kappa_T ratio)/sqrt(n) at every point of Bergua et al., the density residuals times sqrt(w/S_tol2),
# and a squared hinge penalty that keeps X of all sites in the class. A penalty on S alone has no gradient below the
# tolerance. With the density in the sum, the fit can move along the density valley toward a better kappa_T.
# The weight w is lowered step by step (W_SEQ), each step starting from the last; the steps stop when S exceeds the
# second tolerance, or when the rms of ln(kappa_T ratio) falls below 0.1 % (S_kappa < SK_STOP), well inside the
# uncertainty of kappa_T. Every step is kept, so the path is the trade-off between kappa_T and the density.
const W_SEQ = (10.0, 3.0, 1.0, 0.3, 0.1, 0.03, 0.01, 0.003, 0.001)
const SK_STOP = 1e-6
function refine_residuals(z, w, Xlo, Xhi)
    T = eltype(z)
    try
        return _refine_residuals(z, w, Xlo, Xhi)
    catch
        return fill(T(NaN), nB + sum(d -> length(d.T), data) + 2)
    end
end
function _refine_residuals(z, w, Xlo, Xhi)
    m = model_at(tmpl, z)
    T = eltype(z)
    rd = residuals(tmpl, z, data)                            # weighted: sum(rd²) = S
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
end
function class_limits(c)
    _, a, b = X_CLASSES[c]
    δ = 0.002 * (isfinite(b - a) ? (b - a) : 1.0)
    return (isfinite(a) ? a + δ : a, isfinite(b) ? b - δ : b)
end
# one continuation from the scan point z0 in class c: the solution after each weight
function refine_path(z0, c)
    Xlo, Xhi = class_limits(c)
    z = copy(z0)
    path = Any[]
    for w in W_SEQ
        zr, _, its, status = lm_fit(x -> refine_residuals(x, w, Xlo, Xhi), z, lo, hi, collect(1:12); maxit = maxit)
        S = sum(abs2, residuals(tmpl, zr, data))
        Skr = sum(abs2, refine_residuals(zr, w, Xlo, Xhi)[1:nB])
        push!(path, (w = w, z = zr, S = S, its = its, status = status))
        S > S_tol2 && break                                    # a lower weight only lets S grow further
        Skr < SK_STOP && break                                 # kappa_T reproduced well inside its uncertainty
        z = zr
    end
    return path
end

# jobs: in each class, n_ref eligible points of low S_kappa within S_ref, and n_ref within the second tolerance. They
# are taken in the order of S_kappa, skipping a point that lies within 5 % of the range of every parameter from a start
# already taken in the class, so that the starts differ.
far(a, b) = maximum(abs.(a .- b) ./ (hi .- lo)) > 0.05
jobs = Tuple{Int,Int}[]                      # (class, row of the scan)
for c in eachindex(X_CLASSES), el in (el1, el2)
    rows = findall(q -> el[q] && Xc[q] == c && isfinite(Sk[q]), eachindex(st))
    ntaken = 0
    for q in rows[sortperm(Sk[rows])]
        ntaken >= n_ref && break
        all(t -> far(Z[q, :], Z[t, :]), [t for (cc, t) in jobs if cc == c]) || continue
        push!(jobs, (c, q))
        ntaken += 1
    end
end
println("refinement: ", length(jobs), " continuations (up to ", n_ref, " starts per class and tolerance, from the lowest S_kappa), weights ",
        join(W_SEQ, ", ")); flush(stdout)
paths = Vector{Any}(undef, length(jobs))
t0 = time()
Threads.@threads :dynamic for j in eachindex(jobs)
    c, q = jobs[j]
    t1 = time()
    paths[j] = try
        refine_path(Z[q, :], c)
    catch err
        println("  continuation $j failed: ", first(sprint(showerror, err), 200))
        Any[]
    end
    @printf("  continuation %d (class %d, start %d): %d steps, S/S_ref %s, %.0f s\n", j, c, st[q], length(paths[j]),
            join([@sprintf("%.2f", p.S / S_ref) for p in paths[j]], " "), time() - t1)
    flush(stdout)
end
@printf("refinement done in %.1f min\n", (time() - t0) / 60)

# every step of every path, evaluated with eval_point (eligibility, class, properties)
steps = Any[merge((job = j, class = jobs[j][1], start = st[jobs[j][2]], Sk0 = Sk[jobs[j][2]]), p) for j in eachindex(jobs) for p in paths[j]]
evs = Vector{Any}(undef, length(steps))
Threads.@threads :dynamic for k in eachindex(steps)
    evs[k] = try
        eval_point(tmpl, steps[k].z, data, B, jb, S_ref, S_tol2)
    catch
        nothing
    end
end
runs = Any[merge(s, (ev = e,)) for (s, e) in zip(steps, evs)]
okrun(r, it) = r.ev !== nothing && (it == 1 ? r.ev.eligible1 : r.ev.eligible2) && r.ev.Xclass == r.class
# the eligible scan points stay candidates of their class: in each class and for each tolerance, the scan point of
# lowest S_kappa (from the evaluated scan) enters the comparison with its full evaluation
for c in eachindex(X_CLASSES), (it, el) in enumerate((el1, el2))
    rows = findall(q -> el[q] && Xc[q] == c && isfinite(Sk[q]), eachindex(st))
    isempty(rows) && continue
    q = rows[argmin(Sk[rows])]
    any(r -> r.job == 0 && r.start == st[q], runs) && continue
    ev = eval_point(tmpl, Z[q, :], data, B, jb, S_ref, S_tol2)
    push!(runs, (job = 0, class = c, start = st[q], Sk0 = Sk[q], w = NaN, z = Z[q, :], S = ev.S, its = 0, status = :scan, ev = ev))
end

# promising sets: eligible points, of the scan or of the refinement, within the kappa_T tolerance at every point
inkappa(e) = all(all(abs.(e.rdkT[i]) .<= tolk[i]) for i in eachindex(B))
isprom(r, it) = r.job > 0 && okrun(r, it) && inkappa(r.ev)
open(out("promising.csv"), "w") do io
    println(io, "# promising sets: eligible points within the kappa_T tolerance at every point of Bergua et al. (expanded uncertainty + ",
            "sample difference); source: the scan, or a step (job, w) of the refinement")
    println(io, "source,job,w,start,eligible,eligible_tol2,X_class,S_kappa,", join(ZNAMES, ","))
    for q in findall(prom)
        @printf(io, "scan,0,NaN,%d,%s,%s,%d,%.6e,%s\n", st[q], el1[q], el2[q], Xc[q], Sk[q], join([@sprintf("%.10g", x) for x in Z[q, :]], ","))
    end
    for r in runs
        (isprom(r, 1) || isprom(r, 2)) || continue
        @printf(io, "refinement,%d,%.4g,%d,%s,%s,%d,%.6e,%s\n", r.job, r.w, r.start, okrun(r, 1), okrun(r, 2), r.ev.Xclass,
                r.ev.S_kappa, join([@sprintf("%.10g", x) for x in r.z], ","))
    end
end
println("promising sets (eligible, kappa_T within its tolerance at every point), refinement steps within S_ref / within the second tolerance:")
for (c, (cn, _, _)) in enumerate(X_CLASSES)
    P1 = filter(r -> r.class == c && isprom(r, 1), runs)
    P2 = filter(r -> r.class == c && isprom(r, 2), runs)
    @printf("  %-17s %3d / %3d (from %d / %d starts)\n", cn, length(P1), length(P2), length(unique(r.job for r in P1)),
            length(unique(r.job for r in P2)))
    if !isempty(P1)                          # ranges of the parameters over the promising sets (within S_ref)
        for i in 1:2
            println("      ", COMPS[i], ": ", join([@sprintf("%s %.3g-%.3g", replace(ZNAMES[k], "lnK" => "K"),
                    extrema([k in IDX_LNK ? exp(r.z[k]) : r.z[k] for r in P1])...) for k in 6(i-1)+1:6i], ", "))
        end
    end
end
mean(v) = sum(v) / length(v)
open(out("refine_runs.csv"), "w") do io
    println(io, "# refinement of choose_bin.jl: minimize S_kappa + (w/S_tol2) S with X in the class (hinge penalty, weight $(MU)), ",
            "w lowered step by step; job 0 = the scan point itself; S_tol2 = $(TOL2) S_ref")
    println(io, "job,class,start,w,S_kappa_start,S_kappa,S_over_S_ref,X_all,X_class,eligible,eligible_tol2,iterations,status,",
            join(["RDkT_mean_$(replace(b.label, ":" => "_"))" for b in B], ","), ",", join(ZNAMES, ","))
    for r in runs
        r.job == 0 && continue
        e = r.ev
        @printf(io, "%d,%d,%d,%.4g,%.6e,%.6e,%.5f,%.6f,%d,%s,%s,%d,%s,%s,%s\n", r.job, r.class, r.start, r.w, r.Sk0,
                e === nothing ? NaN : e.S_kappa, e === nothing ? NaN : e.S / S_ref, e === nothing ? NaN : e.Xall,
                e === nothing ? 0 : e.Xclass, okrun(r, 1), okrun(r, 2), r.its, replace(string(r.status), "," => ";"),
                e === nothing ? "NaN,NaN" : join([@sprintf("%.4f", mean(v)) for v in e.rdkT], ","),
                join([@sprintf("%.10g", x) for x in r.z], ","))
    end
end

# ---- 3. candidates: in each class and for each tolerance, the eligible point of lowest S_kappa (refined or not)
letters = "ABCDE"
cands = Any[]
for it in 1:2, c in eachindex(X_CLASSES)
    rs = filter(r -> r.class == c && okrun(r, it), runs)
    isempty(rs) && continue
    best = rs[argmin([r.ev.S_kappa for r in rs])]
    push!(cands, (name = "bin_" * letters[c] * (it == 2 ? "2" : ""), run = merge(best, (tol = it,))))
end
open(out("candidates.csv"), "w") do io
    println(io, "# candidates of choose_bin.jl: the refined point of lowest S_kappa in each class of X (A: weakest association); ",
            "names ending in 2: second density tolerance ($(TOL2) S_ref)")
    println(io, "# RD = 100 (model/exp - 1); u with the measured C_p,m; Cp with C_p,res + Joback; measured dCpdT: ",
            join([@sprintf("%s %.4f", b.label, slope(b.T, b.Cp)) for b in B], ", "), " J/mol/K2")
    println(io, "name,tolerance,class,X_class_name,start,S_over_S_ref,AARD_rho_pct,X_LM,X_CA,X_all,S_kappa,",
            join(["RDkT_mean_$l,RDkT_min_$l,RDkT_max_$l,RDu_mean_$l,RDu_cpmodel_mean_$l,RDCp_mean_$l,dCpdT_$l" for l in [replace(b.label, ":" => "_") for b in B]], ","),
            ",within_kappa_tolerance,bound_all,", join(ZNAMES, ","))
    for cd in cands
        r, e = cd.run, cd.run.ev
        parts = [@sprintf("%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f", mean(e.rdkT[i]), minimum(e.rdkT[i]), maximum(e.rdkT[i]),
                          mean(e.rdu[i]), mean(e.rdu_cpmodel[i]), mean(e.rdcp[i]), e.dcpdT[i]) for i in eachindex(B)]
        wk = all(all(abs.(e.rdkT[i]) .<= tolk[i]) for i in eachindex(B))
        @printf(io, "%s,%d,%d,%s,%d,%.5f,%.5f,%.6f,%.6f,%.6f,%.6e,%s,%s,%s,%s\n", cd.name, r.tol, r.class, X_CLASSES[r.class][1],
                r.start, e.S / S_ref, e.AARD, e.XLM, e.XCA, e.Xall, e.S_kappa, join(parts, ","), wk, e.bound_all,
                join([@sprintf("%.10g", x) for x in r.z], ","))
    end
end
open(out("candidates_props.csv"), "w") do io
    println(io, "# properties of the candidates at the temperatures of Bergua et al. (0.1 MPa); u with the measured C_p,m; Cp = C_p,res + Joback")
    println(io, "name,LMCA,T_K,kappaT_model_1_GPa,kappaT_exp_1_GPa,u_model_m_s,u_exp_m_s,Cp_model_J_mol_K,Cp_exp_J_mol_K,cpres_J_mol_K,alpha_model_1_K,alpha_exp_1_K,rho_model_kg_m3,rho_exp_kg_m3")
    for cd in cands, (i, b) in enumerate(B)
        pr = cd.run.ev.props[i]
        for k in eachindex(b.T)
            @printf(io, "%s,%s,%.2f,%.6f,%.6f,%.2f,%.2f,%.2f,%.2f,%.3f,%.6e,%.6e,%.3f,%.2f\n", cd.name, b.label, b.T[k], 1e9 * pr.kT[k],
                    1e9 * b.kT[k], pr.u[k], b.u[k], pr.cp[k], b.Cp[k], pr.cpres[k], pr.alpha[k], b.alpha[k], pr.rho[k], b.rho[k])
        end
    end
end

println("\ncandidates:")
for cd in cands
    r, e = cd.run, cd.run.ev
    @printf("  %-7s %-17s S %.2f S_ref, X_all %.4f (LM %.4f, CA %.4f); RD kappa_T %s %%; u %s %%; Cp %s %%; dCp/dT %s; m %.2f/%.2f, lambda_r %.1f/%.1f\n",
            cd.name, X_CLASSES[r.class][1], e.S / S_ref, e.Xall, e.XLM, e.XCA,
            join([@sprintf("%+.2f (%+.2f to %+.2f)", mean(v), extrema(v)...) for v in e.rdkT], " / "),
            join([@sprintf("%+.2f", mean(v)) for v in e.rdu], "/"), join([@sprintf("%+.2f", mean(v)) for v in e.rdcp], "/"),
            join([@sprintf("%.3f", v) for v in e.dcpdT], "/"), r.z[1], r.z[7], r.z[4], r.z[10])
end
println(now(), "  written: CSV/promising.csv, CSV/refine_runs.csv, CSV/candidates.csv, CSV/candidates_props.csv")
