# PARAMETER TABLE OF THE SEVEN GROUPS, with every criterion of the framework evaluated in the same way for each group.
#
# A group is one parameter set:
#   group 0          the best of the 64 fits without association (epsilon_HB = 0) of PE_bin_density.jl, the row of
#                    lowest S in CSV/fits_ref_noassoc.csv; its S is the density tolerance S_ref (Phi_rho,ref in the
#                    documents of p03-viscosity);
#   groups A to E    the candidates of choose_bin.jl (CSV/candidates.csv): in each class of X, the eligible point of
#                    lowest S_kappa within S_ref, or within the second tolerance (suffix 2).
# Every group is evaluated with eval_point (bin_eval.jl), as the scan and the refinement were:
#   1. density: S/S_ref, with S_ref = the S of group 0 and the second tolerance (from the repeatability of the meter);
#   2. eligibility: sigma, epsilon and lambda_r of both species inside their bounds, and a single stable liquid at the
#      22 points of our density (tangent-plane distance on 47 trial compositions not below -1e-4; no vapor);
#   3. class of X: X of all sites in LM:CA 1:1 at 298.15 K and 0.1 MPa (A >= 0.99, B 0.9-0.99, C 0.5-0.9, D 0.1-0.5,
#      E < 0.1);
#   4. kappa_T against Bergua et al. (2022), 38 points: S_kappa; within the kappa_T tolerance at every point (expanded
#      uncertainty plus the sample difference); within 1 % at every point (the rule that stores a set);
#   5. vapor pressure of LM:CA 1:1 against Dietz et al. (2019), a flag only: agreement when the total and the menthol
#      partial pressure lie within 0.8-2.0 times the data at 333, 353 and 373 K.
# A group meets every criterion when it lies within the second tolerance, is eligible and has kappa_T within 1 % at
# every point. The vapor pressure never removes a group.
# Checks: groups A to E reproduce CSV/candidates.csv and CSV/candidates_psat.csv; group 0 reproduces S_ref.
#
# Run from this folder:
#   julia -t 8 --project=julia_env tools/parameter_sets.jl > logs/parameter_sets.log
# Writes CSV/parameter_sets.csv (the parameters as printed in the source files, full precision).
include(joinpath(@__DIR__, "..", "bin_common.jl"))
include(joinpath(@__DIR__, "..", "bin_eval.jl"))
using Printf, Dates, Statistics

const HERE = normpath(joinpath(@__DIR__, ".."))
const GROUPS = ["0", "A", "A2", "B", "C2", "D", "E"]          # in the order of the classes of X (0: no association)
const STORED = ["B", "D", "E", "A2"]                          # stored in the Clapeyron database by store_candidates.jl
println("================ PARAMETER TABLE OF THE GROUPS: saft (p03-viscosity) ================")
println(now(), "  Clapeyron ", pkgversion(Clapeyron), "; threads: ", Threads.nthreads())
ok_all = true
check(ok, what) = (global ok_all &= ok; println(ok ? "  ok       " : "  PROBLEM  ", what); ok)
csv(f) = joinpath(HERE, "CSV", f)

data = load_density()
@printf("density: %s; %d points from %s\n", join([d.label for d in data], ", "), sum(d -> length(d.T), data),
        relpath(RHO_FILE, HERE))
tmpl = make_template()
B    = load_bergua()
jb   = joback_ideal()
D    = load_dietz()
S_ref, S_tol2 = S_tolerances()
TOL2 = S_tol2 / S_ref
@printf("S_ref = %.6e (Phi_rho,ref); second tolerance %.6e = %.2f S_ref\n", S_ref, S_tol2, TOL2)

# ---- the parameters of each group, as strings (no reformatting)
ref = read_table(csv("fits_ref_noassoc.csv"))
kref = argmin(column(ref, "S"))
cand = read_table(csv("candidates.csv"))
cnames = column(cand, "name"; T = String)
zstr = Dict{String,Vector{String}}()
src = Dict{String,String}()
let hdr = ref[1], row = ref[2][kref]
    zstr["0"] = [row[findfirst(==(n), hdr)] for n in ZNAMES]
    src["0"] = @sprintf("fits_ref_noassoc.csv start %s (lowest S)", row[findfirst(==("start"), hdr)])
end
for g in GROUPS[2:end]
    k = findfirst(==("bin_" * g), cnames)
    zstr[g] = [cand[2][k][findfirst(==(n), cand[1])] for n in ZNAMES]
    src[g] = @sprintf("candidates.csv %s (start %s)", "bin_" * g, cand[2][k][findfirst(==("start"), cand[1])])
end
Z = Dict(g => parse.(Float64, zstr[g]) for g in GROUPS)
check(Z["0"][5] == 0 && Z["0"][11] == 0, "group 0 has epsilon_HB = 0 for both species (no association)")

# ---- the kappa_T tolerance at every point (as choose_bin.jl): expanded uncertainty + sample difference
sd = read_table(csv("sample_difference.csv"))
dk = Dict(zip(column(sd, "LMCA"; T = String), column(sd, "dkappaT_rel_pct")))
tolk = [100 .* b.UkT ./ b.kT .+ dk[b.label] for b in B]
@printf("kappa_T tolerance: %s %%\n", join([@sprintf("%s %.2f-%.2f", b.label, extrema(t)...) for (b, t) in zip(B, tolk)], ", "))

# ---- the vapor pressure flag (as psat_check.jl)
const R_GAS = 8.314462618
const BAND = (0.8, 2.0)
iT = findall(t -> t >= 330, D.T)
function psat_flag(m)
    ps = psat_point(m, D.T)
    ok = all(isfinite, ps.p)
    ratio, rLM = ps.p ./ D.p, ps.pLM ./ D.pLM
    agree = ok && all(BAND[1] .<= ratio[iT] .<= BAND[2]) && all(BAND[1] .<= rLM[iT] .<= BAND[2])
    x = 1 ./ D.T
    y = log.(ps.p)
    dH = ok ? -R_GAS * sum((x .- mean(x)) .* (y .- mean(y))) / sum(abs2, x .- mean(x)) / 1e3 : NaN
    return (ratio = ratio, rLM = rLM, agree = agree, dH = dH)
end

# ---- evaluation
res = Dict{String,Any}()
lk = ReentrantLock()
t0 = time()
Threads.@threads :dynamic for g in GROUPS
    ev = eval_point(tmpl, Z[g], data, B, jb, S_ref, S_tol2)
    m = model_at(tmpl, Z[g])
    inside = all(all(abs.(r) .<= t) for (r, t) in zip(ev.rdkT, tolk))
    ps = psat_flag(m)
    lock(lk) do
        res[g] = (ev = ev, inside = inside, ps = ps)
    end
end
@printf("evaluated in %.1f min\n", (time() - t0) / 60)

# ---- checks against the files of the choice
println("\nChecks:")
ctab(n, g) = parse(Float64, cand[2][findfirst(==("bin_" * g), cnames)][findfirst(==(n), cand[1])])
for g in GROUPS[2:end]
    e = res[g].ev
    d = [abs(e.S / S_ref - ctab("S_over_S_ref", g)), abs(e.Xall - ctab("X_all", g)),
         abs(e.S_kappa / ctab("S_kappa", g) - 1), abs(mean(e.rdkT[1]) - ctab("RDkT_mean_1_1", g)),
         abs(mean(e.rdkT[2]) - ctab("RDkT_mean_1_2", g))]
    check(d[1] < 1e-4 && d[2] < 1e-5 && d[3] < 1e-4 && d[4] < 1e-3 && d[5] < 1e-3,
          @sprintf("%-2s reproduces candidates.csv: S/S_ref, X, S_kappa, mean RD of kappa_T (largest differences %.1e, %.1e, %.1e, %.1e, %.1e)",
                   g, d...))
end
pt = read_table(csv("candidates_psat.csv"))
pn = column(pt, "name"; T = String)
for g in GROUPS[2:end]
    k = findfirst(==("bin_" * g), pn)
    want = [column(pt, "ratio_$(t)")[k] for t in ("313", "333", "353", "373")]
    dev = maximum(abs.(res[g].ps.ratio ./ want .- 1))
    check(dev < 2e-3, @sprintf("%-2s reproduces the vapor-pressure ratios of candidates_psat.csv (largest relative difference %.1e)", g, dev))
end
check(abs(res["0"].ev.S / S_ref - 1) < 1e-5, @sprintf("group 0 reproduces S_ref (S/S_ref = %.7f)", res["0"].ev.S / S_ref))
check(res["0"].ev.Xall == 1.0, "group 0: X = 1 at every site (no association)")

# ---- the criteria and the status of each group
# within S_ref: group 0 is S_ref itself; its parameters are printed with 8 digits in fits_ref_noassoc.csv, which raises
# its S slightly, so the comparison allows 1e-6
within_ref(e) = e.S <= S_ref * (1 + 1e-6)
function status(g)
    r = res[g]
    e = r.ev
    fails = String[]
    within_ref(e) || push!(fails, e.S <= S_tol2 ? "Phi_rho above Phi_rho_ref (within the second tolerance)" : "Phi_rho above the second tolerance")
    isempty(e.bound_core) || push!(fails, "not eligible: at a bound (" * e.bound_core * ")")
    e.stable == :stable || push!(fails, e.stable == :unstable_liquid ?
        @sprintf("not eligible: second liquid (lowest tpd %.3g in %s at %.2f K; trial x_LM %.3g)", e.stab.tpd, e.stab.mix, e.stab.T, e.stab.xw) :
        "not eligible: " * string(e.stable))
    maxkt = maximum(maximum(abs.(v)) for v in e.rdkT)
    maxkt <= 1 || push!(fails, @sprintf("kappa_T outside 1 %% (largest |RD| %.1f %%)", maxkt))
    meets = e.eq2 && e.eligible2 && maxkt <= 1
    return (fails = fails, meets = meets, maxkt = maxkt)
end
println("\nGroups (S_ref = Phi_rho,ref; second tolerance $(round(TOL2; digits = 2)) S_ref):")
@printf("  %-3s %-10s %-17s %8s %-9s %-9s %10s %15s %8s %6s %6s %s\n", "grp", "S/S_ref", "class of X", "X all",
        "eligible", "stable", "S_kappa", "mean RD kT %", "max|RD|", "psat", "stored", "criteria failed")
for g in GROUPS
    e, s = res[g].ev, status(g)
    cls = g == "0" ? "none (X = 1)" : X_CLASSES[e.Xclass][1]
    @printf("  %-3s %-10.4f %-17s %8.5f %-9s %-9s %10.3e %7.2f / %5.2f %8.2f %6s %6s %s\n", g, e.S / S_ref, cls, e.Xall,
            e.eligible2, e.stable == :stable, e.S_kappa, mean(e.rdkT[1]), mean(e.rdkT[2]), s.maxkt,
            res[g].ps.agree ? "agrees" : "flag", g in STORED, isempty(s.fails) ? "none" : join(s.fails, "; "))
end
for g in GROUPS
    check(status(g).meets == (g in STORED), @sprintf("%-2s meets every criterion exactly when it is stored (%s)", g, g in STORED))
end

# ---- the table
cols = ["group", "source", "association", "X_class", "X_class_name", "S", "S_over_S_ref", "within_S_ref",
        "within_tol2", "AARD_rho_pct", "bound_core", "bound_all", "stable", "tpd_min", "tpd_T_K", "tpd_mixture",
        "tpd_x_LM_trial", "eligible", "X_LM", "X_CA", "X_all", "S_kappa", "RDkT_mean_1_1", "RDkT_mean_1_2",
        "RDkT_maxabs", "within_kappa_tolerance", "kappaT_within_1pct", "RDu_mean_1_1", "RDu_mean_1_2",
        "RDCp_mean_1_1", "RDCp_mean_1_2", "psat_ratio_313", "psat_ratio_333", "psat_ratio_353", "psat_ratio_373",
        "psat_agrees", "meets_all_criteria", "stored", "criteria_failed"]
open(csv("parameter_sets.csv"), "w") do io
    println(io, "# The seven groups (parameter sets) of p03-viscosity, by tools/parameter_sets.jl on ", Dates.today(),
            ". Group 0: best of the 64 fits without association (its S is S_ref = Phi_rho,ref); A-E: candidates of choose_bin.jl (suffix 2: second density tolerance)")
    println(io, "# S = Phi_rho (density objective); S_kappa = Phi_kappa; eligible: sigma, epsilon, lambda_r inside their bounds and one stable liquid at the 22 density points; X at LM:CA 1:1, 298.15 K, 0.1 MPa")
    println(io, "# RD in %, against Bergua et al. (2022); kappaT_within_1pct: |RD| <= 1 % at all 38 points (the rule that stores a set); psat: model/Dietz et al. (2019), LM:CA 1:1, flag only")
    println(io, "# meets_all_criteria: within the second tolerance, eligible and kappa_T within 1 %; parameters (last 12 columns) as printed in the source file")
    println(io, join(vcat(cols, ZNAMES), ","))
    for g in GROUPS
        e, s, ps = res[g].ev, status(g), res[g].ps
        cls = g == "0" ? 0 : e.Xclass
        clsname = g == "0" ? "none (X = 1)" : X_CLASSES[e.Xclass][1]
        vals = Any[g, src[g], g == "0" ? "none" : "2B sites (dufal rule)", cls, clsname,
                   @sprintf("%.10g", e.S), @sprintf("%.7f", e.S / S_ref), within_ref(e), e.eq2, @sprintf("%.5f", e.AARD),
                   e.bound_core, e.bound_all, e.stable, @sprintf("%.6g", e.stab.tpd), @sprintf("%.2f", e.stab.T),
                   e.stab.mix, @sprintf("%.6g", e.stab.xw), e.eligible2,
                   @sprintf("%.6f", e.XLM), @sprintf("%.6f", e.XCA), @sprintf("%.6f", e.Xall), @sprintf("%.7e", e.S_kappa),
                   @sprintf("%.4f", mean(e.rdkT[1])), @sprintf("%.4f", mean(e.rdkT[2])), @sprintf("%.4f", s.maxkt),
                   res[g].inside, s.maxkt <= 1,
                   @sprintf("%.4f", mean(e.rdu[1])), @sprintf("%.4f", mean(e.rdu[2])),
                   @sprintf("%.4f", mean(e.rdcp[1])), @sprintf("%.4f", mean(e.rdcp[2])),
                   (@sprintf("%.4g", r) for r in ps.ratio)..., ps.agree, s.meets, g in STORED,
                   (isempty(s.fails) ? "none" : join(s.fails, " | "))]
        line = vcat(string.(vals), zstr[g])
        any(f -> occursin(',', f), line) && error("a field of group $g contains a comma")
        println(io, join(line, ","))
    end
end
tab = read_table(csv("parameter_sets.csv"))
check(length(tab[2]) == length(GROUPS), "CSV/parameter_sets.csv has the seven groups")
check(all(parse.(Float64, [r[findfirst(==(n), tab[1])] for r in tab[2] for n in ZNAMES]) ==
          vcat([Z[g] for g in GROUPS]...)), "its parameters read back exactly")
println("\nAll checks passed: ", ok_all)
