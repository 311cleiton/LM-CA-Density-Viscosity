# Groups 2 and 3.1 of reports/2026-11-13-TODO-EntropyScaling-binary-LM-CA.md, in the refit of
# reports/2026-11-17-TODO-refit-LM-CA-1-1-and-1-2.md (group 6): the entropy-scaling parameters of LM and
# CA for each candidate, fitted to our viscosity at 1 bar (LM:CA 1:1 and 1:2 together, 18 points), and the
# prediction of the viscosity at 50 bar (18 points, not fitted).
#   - Full fit: the eight alphas of the package (alpha_ln, alpha_1, alpha_2, alpha_3 of each species; alpha_0 = 0).
#   - Subsets: every nonempty subset of the four alpha types, each type free for both species (15 fits); the others 0.
#   - Per mixture: one set of four alphas for each mixture alone (alpha_LM = alpha_CA). With two mixtures, the linear
#     mixing rule makes the full fit equal to these two fits (the 2 x 2 map of the compositions is invertible): checked.
#   - Checks: the package's viscosity() with the fitted alphas reproduces the fitted values; Levenberg-Marquardt
#     (LsqFit, as the package) from random starts and from zero reaches the same viscosities; for one species, the fit
#     code gives the alphas of the package's fitting constructor ESFramework(components, eos, data).
# The scaled data depend only on the EoS and the zero-density reference (CSV/zero_density.csv), not on the alphas.
# Writes CSV/es_params.csv, CSV/es_points.csv and CSV/es_conditioning.csv.
# Run from this folder:
#   julia --project=julia_env ES_fit.jl > logs/es_fit.log
include(joinpath(@__DIR__, "es_bin_common.jl"))
using Dates

println("================ ES_fit.jl: ", Dates.format(now(), "yyyy-mm-ddTHH:MM:SS"), " ================")
runs = load_visc()
ok = Bool[]
check(name, cond) = (push!(ok, cond); @printf("  %-100s %s\n", name, cond ? "ok" : "FAILED"))
aard(d) = mean(abs.(d))

# subsets of the alpha types (1 = alpha_ln, 2 = alpha_1, 3 = alpha_2, 4 = alpha_3), each free for both species
const TYPE_SHORT = ("ln", "1", "2", "3")
subset_name(t) = "a" * join(TYPE_SHORT[k] for k in t)
const SUBSETS = sort([findall([((mask >> (k - 1)) & 1) == 1 for k in 1:4]) for mask in 1:15]; by = t -> (length(t), t))
free_cols(t) = sort(vcat(collect(t), collect(t) .+ 4))

param_rows = Dict{String,Any}[]
point_rows = Dict{String,Any}[]
cond_rows  = Dict{String,Any}[]

# the viscosity of every point for the alphas a: through the package's viscosity() and through the scaled points
function predict(eos, zd, a, P, pts)
    param = es_param(eos, zd; alphas = a)
    model = es_model(eos, param)
    eta_pkg = [viscosity(model, q.p, q.T, q.x; phase = :liquid) for q in pts]
    eta_pt  = [eta_from_point(param, eos, q.T, q.x, P[k], lneta_s(a, P[k].ss, q.x)) for (k, q) in enumerate(pts)]
    return eta_pkg, eta_pt
end

function summarize!(row, pts, eta)
    dev = 100 .* (eta ./ [q.eta for q in pts] .- 1)
    for (p, tag) in ((1e5, "1bar"), (50e5, "50bar"))
        k = findall(q -> q.p == p, pts)
        row["AARD_$(tag)_pct"] = aard(dev[k])
        row["MAXD_$(tag)_pct"] = maximum(abs.(dev[k]))
        for mx in MIXTURES
            km = findall(q -> q.p == p && q.label == mx, pts)
            row["AARD_$(tag)_$(mx)_pct"] = aard(dev[km])
        end
    end
    # pressure effect eta(50 bar)/eta(1 bar) - 1, model and data, mean over the temperatures of each mixture
    for mx in MIXTURES
        k1 = findall(q -> q.p == 1e5 && q.label == mx, pts)
        k50 = findall(q -> q.p == 50e5 && q.label == mx, pts)
        row["dp_effect_model_$(mx)_pct"] = 100 * mean(eta[k50] ./ eta[k1] .- 1)
        row["dp_effect_data_$(mx)_pct"] = 100 * mean([pts[i].eta for i in k50] ./ [pts[i].eta for i in k1] .- 1)
    end
    return dev
end

for n in CANDIDATES
    println("\n==== candidate ", n)
    eos = load_candidate(n)
    zd = load_zero_density(n)
    param0 = es_param(eos, zd)
    # all points: 1 bar first, then 50 bar; within each pressure the mixtures in the order of MIXTURES
    pts = [(run = r.name, label = r.label, x = r.x, p = r.p, T = T, eta = r.eta[k])
           for p in (1e5, 50e5) for mx in MIXTURES for r in runs if r.p == p && r.label == mx for (k, T) in enumerate(r.T)]
    P = [scaled_point(param0, eos, q.p, q.T, q.x, q.eta) for q in pts]
    i1 = findall(q -> q.p == 1e5, pts)
    A = reduce(vcat, permutedims.([design_row(P[k].ss, pts[k].x) for k in i1]))
    y = [P[k].lnYs for k in i1]
    @printf("  s^s at 1 bar: %s\n", join([@sprintf("%s %.4f-%.4f", mx, extrema(P[k].ss for k in i1 if pts[k].label == mx)...) for mx in MIXTURES], ", "))
    @printf("  zero-density reference: Y0+min LM %.6f, CA %.6f%s\n", zd.Y0min..., any(zd.fallback) ? " (fallback for " * join(["LM", "CA"][zd.fallback], ", ") * ")" : "")

    variants = Any[("full", collect(1:8), nothing)]
    append!(variants, [(subset_name(t), free_cols(t), nothing) for t in SUBSETS if length(t) < 4])
    append!(variants, [("mixture " * mx, nothing, mx) for mx in MIXTURES])
    full_eta = nothing
    for (vname, free, mx) in variants
        if mx === nothing
            f = fit_alphas(A, y; free = free)
            a = f.alphas
            sv = f.sv
        else
            # one mixture alone, alpha_LM = alpha_CA: the columns of the two species add up (x_LM + x_CA = 1)
            km = [j for (j, k) in enumerate(i1) if pts[k].label == mx]
            Am = A[km, 1:4] .+ A[km, 5:8]
            am = Am \ y[km]
            a = vcat(am, am)
            sv = svdvals(Am)
        end
        eta_pkg, eta_pt = predict(eos, zd, a, P, pts)
        row = Dict{String,Any}("candidate" => n, "variant" => vname, "n_alpha" => mx === nothing ? length(free) : 4,
                               "fallback" => any(zd.fallback))
        for (j, nm) in enumerate(ALPHA_NAMES)
            row[nm * "_LM"], row[nm * "_CA"] = a[j], a[4+j]
        end
        row["cond"] = sv[1] / sv[end]
        dev = summarize!(row, pts, eta_pkg)
        if mx !== nothing
            # the per-mixture fit is judged on its own mixture only
            k1 = findall(q -> q.p == 1e5 && q.label == mx, pts)
            k50 = findall(q -> q.p == 50e5 && q.label == mx, pts)
            row["AARD_1bar_pct"], row["AARD_50bar_pct"] = aard(dev[k1]), aard(dev[k50])
            row["MAXD_1bar_pct"], row["MAXD_50bar_pct"] = maximum(abs.(dev[k1])), maximum(abs.(dev[k50]))
            for m2 in MIXTURES
                m2 == mx && continue
                for key in ("AARD_1bar_$(m2)_pct", "AARD_50bar_$(m2)_pct", "dp_effect_model_$(m2)_pct", "dp_effect_data_$(m2)_pct")
                    delete!(row, key)
                end
            end
        end
        push!(param_rows, row)
        rel = maximum(abs.(eta_pt ./ eta_pkg .- 1))
        vname == "full" && check(@sprintf("%-3s package viscosity() = inverse scaling of the fitted ln eta^s (largest relative difference %.1e)", n, rel), rel < 1e-10)
        if vname == "full" || (mx !== nothing)
            for (k, q) in enumerate(pts)
                (mx !== nothing && q.label != mx) && continue
                push!(point_rows, Dict{String,Any}("candidate" => n, "variant" => vname, "run" => q.run, "mixture" => q.label,
                    "x_LM" => q.x[1], "p_Pa" => q.p, "T_K" => q.T, "eta_exp_mPa_s" => 1e3 * q.eta,
                    "eta_model_mPa_s" => 1e3 * eta_pkg[k], "dev_pct" => dev[k], "s_res_J_mol_K" => P[k].s, "s_s" => P[k].ss,
                    "lneta_s_exp" => P[k].lnYs, "lneta_s_model" => lneta_s(a, P[k].ss, q.x), "V_m3_mol" => P[k].V))
            end
        end
        if vname == "full"
            full_eta = eta_pkg
            # conditioning of the full fit: singular values, standard errors of the alphas from the residual variance
            res = A * a .- y
            s2 = sum(abs2, res) / (length(y) - 8)
            U, S, V = svd(A)
            se = sqrt.(s2 .* diag(V * Diagonal(1 ./ S .^ 2) * V'))
            crow = Dict{String,Any}("candidate" => n, "rms_lneta_s" => sqrt(sum(abs2, res) / length(y)))
            for k in 1:8
                crow["sv$(k)"] = S[k]
                crow["se_rel_$(k)"] = se[k] / abs(a[k])
            end
            # the alphas rounded to 6 and 10 significant digits: largest relative change of the viscosity at all points
            for d in (6, 10)
                er, _ = predict(eos, zd, round.(a; sigdigits = d), P, pts)
                crow["max_rel_change_eta_$(d)sig_pct"] = 100 * maximum(abs.(er ./ eta_pkg .- 1))
            end
            @printf("  alphas rounded to 6 / 10 significant digits: viscosity changes by up to %.2g / %.2g %%\n",
                    crow["max_rel_change_eta_6sig_pct"], crow["max_rel_change_eta_10sig_pct"])
            push!(cond_rows, crow)
            @printf("  full fit: singular values %s (cond %.2g); rms of ln eta^s %.2e; relative standard errors of the alphas %s\n",
                    join([@sprintf("%.3g", s) for s in S], " "), S[1] / S[end], crow["rms_lneta_s"],
                    join([@sprintf("%.2g", se[k] / abs(a[k])) for k in 1:8], " "))
            @printf("  alphas LM (ln, 1, 2, 3): %s\n  alphas CA (ln, 1, 2, 3): %s\n", join([@sprintf("%.6g", v) for v in a[1:4]], ", "),
                    join([@sprintf("%.6g", v) for v in a[5:8]], ", "))
        end
        bymix(key, f) = join([Printf.format(Printf.Format(f), get(row, replace(key, "MX" => mx), NaN)) for mx in MIXTURES], " / ")
        @printf("  %-12s %d alphas  1 bar AARD %.3f %% (%s: %s; max %.3f) | 50 bar AARD %.2f %% (%s) | effect model %s %%, data %s %%\n",
                vname, row["n_alpha"], row["AARD_1bar_pct"], join(MIXTURES, " / "), bymix("AARD_1bar_MX_pct", "%.3f"),
                row["MAXD_1bar_pct"], row["AARD_50bar_pct"], bymix("AARD_50bar_MX_pct", "%.2f"),
                bymix("dp_effect_model_MX_pct", "%.2f"), bymix("dp_effect_data_MX_pct", "%.2f"))
    end

    # Levenberg-Marquardt of LsqFit, as the package (log of the scaled model, ForwardDiff Jacobian), on the full fit
    # from five random starts (seeded) and from zero (the start of EntropyScaling 0.4.3)
    fa = fit_alphas(A, y).alphas
    worst_eta = 0.0
    for start in vcat([(Random.seed!(s); randn(8)) for s in 1:5], [zeros(8)])
        fitfun(s_and_x, p) = [lneta_s(p, s_and_x[k, 1], (s_and_x[k, 2], 1 - s_and_x[k, 2])) for k in 1:size(s_and_x, 1)]
        X = hcat([P[k].ss for k in i1], [pts[k].x[1] for k in i1])
        sol = LsqFit.curve_fit(fitfun, X, y, start; autodiff = :forwarddiff, maxIter = 10_000)
        e1, _ = predict(eos, zd, LsqFit.coef(sol), P, pts)
        worst_eta = max(worst_eta, maximum(abs.(e1 ./ full_eta .- 1)))
    end
    check(@sprintf("%-3s Levenberg-Marquardt from 5 random starts and from zero gives the viscosities of the direct solution (largest relative difference %.1e)", n, worst_eta),
          worst_eta < 1e-4)
end

# ---------------------------------------------------------------------------------------------------------------------
println("\nOne species: the fit code against the package's fitting constructor ESFramework(components, eos, data)")
# up to three species, of different candidates and alternating LM, CA, LM, among those whose minimum of Y0+ the
# package's own search finds (the fitting constructor uses that search)
zdt = read_table(joinpath(@__DIR__, "CSV", "zero_density.csv"))
zcand, zsp = column(zdt, "candidate"; T = String), column(zdt, "species"; T = String)
zok = [k for k in eachindex(zcand) if column(zdt, "pkg_status"; T = String)[k] == "ok" && column(zdt, "bd_status"; T = String)[k] == "interior"]
picks = Tuple{String,Int}[]
for want in (1, 2, 1)
    pre = want == 1 ? "LM_" : "CA_"
    k = findfirst(k -> startswith(zsp[k], pre) && !any(p -> p[1] == zcand[k], picks), zok)
    k === nothing && (k = findfirst(k -> !any(p -> p == (zcand[k], startswith(zsp[k], "LM_") ? 1 : 2), picks), zok))
    k === nothing && break
    push!(picks, (zcand[zok[k]], startswith(zsp[zok[k]], "LM_") ? 1 : 2))
end
check(@sprintf("species compared with the package's fitting constructor: %s", join(["$(n) $(i == 1 ? "LM" : "CA")" for (n, i) in picks], ", ")),
      !isempty(picks))
for (n, i) in picks
    eos = load_candidate(n)
    pe = CL.split_model(eos)[i]
    r = run_of(runs, "1:1", 1)
    data = ViscosityData(copy(r.T), fill(r.p, length(r.T)), nothing, copy(r.eta), :unknown)
    Random.seed!(1)
    pkg = ESFramework(pe.components, pe, [data])
    pp = pkg[Viscosity()]
    a_pkg = [pp.αln.values[1], pp.α1.values[1], pp.α2.values[1], pp.α3.values[1]]
    c = ce_species(pe)
    bd = y0min_bounded(c.ce, pe, c.eps)
    α0, α1, α2, α3, αln = ES.get_α0(Viscosity(), pe.components)
    param1 = ES.ESFrameworkParam(α0, α1, α2, α3, αln, pe.params.segment, CL.SingleParam("minimum(Y₀⁺)", pe.components, [bd.Y0min]), c.ce, Viscosity())
    rows = [begin
                V = volume(pe, r.p, T)
                s = sres(pe, V, T, [1.0])
                ss = ES.scaling_variable(param1, s)
                (collect(es_basis(ss)), log(ES.scaling(param1, pe, r.eta[k], T, 1 / V, s)))
            end for (k, T) in enumerate(r.T)]
    A1 = reduce(vcat, permutedims.(first.(rows)))
    a_own = A1 \ last.(rows)
    d = maximum(abs.(a_own ./ a_pkg .- 1))
    eta_pkg = [viscosity(pkg, r.p, T) for T in r.T]
    set_alphas_1(p, a) = (p.αln.values .= a[1]; p.α1.values .= a[2]; p.α2.values .= a[3]; p.α3.values .= a[4]; p)
    own = ES.ESFramework(pe.components, ES.ESFrameworkParam[set_alphas_1(param1, a_own)], pe, ES.REF_FRAMEWORK)
    deta = maximum(abs.([viscosity(own, r.p, T) for T in r.T] ./ eta_pkg .- 1))
    check(@sprintf("%-10s (1:1 data at 1 bar as if of the pure species): viscosities equal those of the package within %.1e (alphas within %.1e)",
                   pe.components[1], deta, d), deta < 1e-7)
end

acols = vcat([[nm * "_LM", nm * "_CA"] for nm in ALPHA_NAMES]...)
mcols = vcat([["AARD_$(t)_$(mx)_pct" for mx in MIXTURES] for t in ("1bar", "50bar")]...)
ecols = vcat([["dp_effect_model_$(mx)_pct", "dp_effect_data_$(mx)_pct"] for mx in MIXTURES]...)
open(joinpath(@__DIR__, "CSV", "es_params.csv"), "w") do io
    println(io, "# Entropy-scaling parameters of LM and CA for each candidate (ESFramework of EntropyScaling 0.4.1), fitted to our viscosity at 1 bar by ES_fit.jl")
    println(io, "# variant: full (eight alphas), a<types> (the alpha types listed free for both species, the others 0), or 'mixture <m>' (four alphas fitted to that mixture alone, alpha_LM = alpha_CA; its AARD_1bar/50bar refer to that mixture)")
    println(io, "# AARD_*: average absolute relative deviation of the viscosity; dp_effect: mean over the temperatures of eta(50 bar)/eta(1 bar) - 1; fallback: true when a species of the candidate has no minimum of Y0+ and takes the Y0+min of the other species (decision 5)")
    cols = vcat(["candidate", "variant", "n_alpha", "fallback"], acols, ["cond", "AARD_1bar_pct", "MAXD_1bar_pct", "AARD_50bar_pct", "MAXD_50bar_pct"], mcols, ecols)
    println(io, join(cols, ","))
    for r in param_rows
        println(io, join([c in acols ? @sprintf("%.17g", r[c]) : (haskey(r, c) ? fmtcell(r[c]) : "") for c in cols], ","))
    end
end
write_rows(joinpath(@__DIR__, "CSV", "es_points.csv"), point_rows,
           ["candidate", "variant", "run", "mixture", "x_LM", "p_Pa", "T_K", "eta_exp_mPa_s", "eta_model_mPa_s", "dev_pct",
            "s_res_J_mol_K", "s_s", "lneta_s_exp", "lneta_s_model", "V_m3_mol"];
           comments = ["Viscosity of the full fit (8 alphas, 1 bar fitted, 50 bar predicted) and of the per-mixture fits at every point, by ES_fit.jl",
                       "dev_pct = 100 (eta_model/eta_exp - 1); s_s and lneta_s: scaled residual entropy and scaled viscosity of the framework"])
write_rows(joinpath(@__DIR__, "CSV", "es_conditioning.csv"), cond_rows,
           vcat(["candidate", "rms_lneta_s"], ["sv$k" for k in 1:8], ["se_rel_$k" for k in 1:8],
                ["max_rel_change_eta_6sig_pct", "max_rel_change_eta_10sig_pct"]);
           comments = ["Full fit: singular values of the design matrix (points at 1 bar x 8) and relative standard errors of the eight alphas (order: ln, 1, 2, 3 of LM, then of CA), by ES_fit.jl",
                       "max_rel_change_eta_<d>sig_pct: largest relative change of the viscosity at the 36 points when the eight alphas are rounded to d significant digits"])
# With two mixtures, the full fit (eight alphas, linear mixing in mole fraction) equals the fits of each mixture alone
# at every point, at 1 bar (fitted) and at 50 bar (predicted)
println("\nFull fit and fits of each mixture alone (two mixtures):")
for n in CANDIDATES
    full = Dict((r["run"], r["T_K"]) => r["eta_model_mPa_s"] for r in point_rows if r["candidate"] == n && r["variant"] == "full")
    mix = Dict((r["run"], r["T_K"]) => r["eta_model_mPa_s"] for r in point_rows
               if r["candidate"] == n && r["variant"] == "mixture " * r["mixture"])
    d = maximum(abs(mix[k] / full[k] - 1) for k in keys(full))
    check(@sprintf("%-3s the full fit equals the fits of each mixture alone at all %d points (largest relative difference %.1e)",
                   n, length(full), d), Set(keys(full)) == Set(keys(mix)) && d < 1e-8)
end
println("\nAll checks passed: ", all(ok), " (", count(ok), " of ", length(ok), ")")
