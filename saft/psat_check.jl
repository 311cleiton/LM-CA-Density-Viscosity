# COMPLEMENTARY CHECK: VAPOR PRESSURE OF DIETZ ET AL. (task 2 of reports/2026-11-10-TODO-SAFTVRMie-map-Bergua-2022.md,
# Section 4.5). The vapor pressure is a phase-equilibrium property, which the single-phase data of Bergua et al. cannot
# test. It enters neither the fit nor the choice, it is not combined with S_kappa, and it does not reorder or remove
# the candidates: a candidate that it contradicts is flagged and kept.
#
# For each candidate (CSV/candidates.csv) and for every promising set (CSV/promising.csv): the bubble pressure of
# LM:CA 1:1 at 313, 333, 353 and 373 K, with the partial pressures of menthol and decanoic acid (p y_i).
#   - S_p = mean of ln(p_model/p_exp)² and the AARD of the total, with the published and the corrected totals;
#   - the apparent enthalpy of vaporization, -R d(ln p)/d(1/T) over the four temperatures;
#   - the ratio of the menthol partial pressure to the measured one; that of decanoic acid with the caveat of Section 1.3.
# Agreement within the limitations of Section 1.3: at 333, 353 and 373 K the total of the model and its menthol partial
# pressure both lie between 0.8 and 2.0 times the published values (menthol carries most of the measured total, so
# a total made up of decanoic acid alone does not agree). 0.8 and 1.2 are the stated uncertainty (20 %); 2.0 = 1.2/0.6 allows a measured total up
# to 40 % low. 313 K is left out: there the total (6.6 Pa) is comparable
# to the scatter of the repeats.
#
# Run from this folder, after choose_bin.jl:
#   julia -t 8 --project=julia_env psat_check.jl [candidates=CSV/candidates.csv] [promising=CSV/promising.csv] [tag]
# Writes CSV/candidates_psat.csv and CSV/promising_psat.csv (with the tag before .csv, for test runs).

include(joinpath(@__DIR__, "bin_common.jl"))
include(joinpath(@__DIR__, "bin_eval.jl"))
using Dates
csv(f) = joinpath(@__DIR__, "CSV", f)
cand_file = length(ARGS) >= 1 ? ARGS[1] : csv("candidates.csv")
prom_file = length(ARGS) >= 2 ? ARGS[2] : csv("promising.csv")
tag       = length(ARGS) >= 3 ? ARGS[3] : ""
out(f) = csv(replace(f, ".csv" => tag * ".csv"))

const R_GAS = 8.314462618
const BAND = (0.8, 2.0)
tmpl = make_template()
D = load_dietz()
iT = findall(t -> t >= 330, D.T)                             # 333, 353 and 373 K for the agreement

function psat_stats(z)
    m = model_at(tmpl, z)
    ps = psat_point(m, D.T)
    ok = all(isfinite, ps.p)
    lr(a, b) = log.(a ./ b)
    Sp = ok ? sum(abs2, lr(ps.p, D.p)) / length(D.T) : NaN
    Spc = ok ? sum(abs2, lr(ps.p, D.pcorr)) / length(D.T) : NaN
    aard = ok ? 100 * sum(abs.(ps.p ./ D.p .- 1)) / length(D.T) : NaN
    x = 1 ./ D.T
    xm = sum(x) / length(x)
    dH(p) = (y = log.(p); ym = sum(y) / length(y); -R_GAS * sum((x .- xm) .* (y .- ym)) / sum(abs2, x .- xm) / 1e3)
    ratio = ps.p ./ D.p
    rLM = ps.pLM ./ D.pLM
    agree = ok && all(BAND[1] .<= ratio[iT] .<= BAND[2]) && all(BAND[1] .<= rLM[iT] .<= BAND[2])
    return (ps = ps, ok = ok, Sp = Sp, Spc = Spc, aard = aard, dH = ok ? dH(ps.p) : NaN, ratio = ratio,
            rLM = rLM, rCA = ps.pCA ./ D.pCA, agree = agree)
end
f3(v) = join([@sprintf("%.4g", x) for x in v], ",")

# ---- candidates
ct = read_table(cand_file)
names = column(ct, "name"; T = String)
Zc = hcat([column(ct, n) for n in ZNAMES]...)
Tl = [@sprintf("%.0f", t) for t in D.T]
open(out("candidates_psat.csv"), "w") do io
    println(io, "# bubble pressure of LM:CA 1:1 for the candidates, compared with Dietz et al. (2019); complementary check only (flag, never reorder or remove)")
    println(io, "# agreement: 0.8 <= p_model/p_published <= 2.0 at 333, 353 and 373 K for the total and for the menthol partial pressure")
    println(io, "name,", join(["p_$t" for t in Tl], ","), ",", join(["pLM_$t" for t in Tl], ","), ",", join(["pCA_$t" for t in Tl], ","), ",",
            join(["ratio_$t" for t in Tl], ","), ",", join(["ratio_LM_$t" for t in Tl], ","), ",S_p,S_p_corr,AARD_pct,dH_app_kJ_mol,agrees")
    for (k, n) in enumerate(names)
        s = psat_stats(Zc[k, :])
        @printf(io, "%s,%s,%s,%s,%s,%s,%.4f,%.4f,%.1f,%.2f,%s\n", n, f3(s.ps.p), f3(s.ps.pLM), f3(s.ps.pCA), f3(s.ratio), f3(s.rLM),
                s.Sp, s.Spc, s.aard, s.dH, s.agree)
        @printf("%-8s total %s Pa (ratio %s); menthol ratio %s; dH_app %.1f kJ/mol; %s\n", n, join([@sprintf("%.3g", x) for x in s.ps.p], "/"),
                join([@sprintf("%.2f", x) for x in s.ratio], "/"), join([@sprintf("%.2f", x) for x in s.rLM], "/"), s.dH,
                s.agree ? "agrees within the limitations" : "flagged: disagrees")
    end
end

# ---- every promising set (for the spread within the classes; not used in the choice)
et = read_table(prom_file)
src, job, st = column(et, "source"; T = String), column(et, "job"; T = Int), column(et, "start"; T = Int)
el1, Xc = column(et, "eligible"; T = String) .== "true", column(et, "X_class"; T = Int)
Ze = hcat([column(et, n) for n in ZNAMES]...)
rows = collect(eachindex(st))
res = Vector{Any}(undef, length(rows))
Threads.@threads :dynamic for q in eachindex(rows)
    res[q] = psat_stats(Ze[rows[q], :])
end
open(out("promising_psat.csv"), "w") do io
    println(io, "# bubble pressure of LM:CA 1:1 for every promising set of ", basename(prom_file), ", for the spread only (not used in the choice)")
    println(io, "source,job,start,eligible,X_class,", join(["p_$t" for t in Tl], ","), ",", join(["ratio_$t" for t in Tl], ","), ",",
            join(["ratio_LM_$t" for t in Tl], ","), ",dH_app_kJ_mol,agrees")
    for (q, s) in zip(rows, res)
        @printf(io, "%s,%d,%d,%s,%d,%s,%s,%s,%.2f,%s
", src[q], job[q], st[q], el1[q], Xc[q], f3(s.ps.p), f3(s.ratio), f3(s.rLM), s.dH, s.agree)
    end
end
println("
promising sets: ", length(rows))
for (c, (cn, _, _)) in enumerate(X_CLASSES)
    k = [q for q in eachindex(rows) if Xc[rows[q]] == c && res[q].ok]
    isempty(k) && continue
    r333 = sort([res[q].ratio[2] for q in k])
    @printf("  %-17s %4d sets: p_model/p_exp at 333 K %.2g to %.2g; menthol %.2g to %.2g; dH_app %.1f to %.1f kJ/mol; agree %d
", cn, length(k),
            r333[1], r333[end], extrema(res[q].rLM[2] for q in k)..., extrema(res[q].dH for q in k)..., count(q -> res[q].agree, k))
end
println(now(), "  written: CSV/candidates_psat.csv, CSV/promising_psat.csv")
