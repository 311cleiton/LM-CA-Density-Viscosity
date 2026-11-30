# Effect of the substitute zero-density reference (decision 5 of reports/2026-11-13-TODO-EntropyScaling-binary-LM-CA.md):
# for every species of a candidate that has no minimum of Y0+ (fallback = true in CSV/zero_density.csv), its Y0+min,
# set to that of the other species of the candidate, is changed by -20 % and +20 %, the eight alphas of that candidate
# are fitted again to the viscosity at 1 bar, and the viscosity at 1 and 50 bar is computed. In the liquid, Y0+min
# enters the scaled viscosity as a constant factor of each mixture (Wilke's rule of the two species), so the fitted
# alphas can absorb part of a change. If no species needs the substitute value, the output file holds only its header.
# Writes CSV/fallback_sensitivity.csv.
# Run from this folder:
#   julia --project=julia_env tools/sensitivity_fallback.jl > logs/sensitivity_fallback.log
include(joinpath(@__DIR__, "..", "es_bin_common.jl"))
using Dates

println("================ sensitivity_fallback.jl: ", Dates.format(now(), "yyyy-mm-ddTHH:MM:SS"), " ================")
HERE = normpath(joinpath(@__DIR__, ".."))
runs = load_visc(joinpath(HERE, "CSV", "raw-visc-data.csv"))
pts = [(label = r.label, x = r.x, p = r.p, T = T, eta = r.eta[k]) for r in runs for (k, T) in enumerate(r.T)]
rows = Dict{String,Any}[]
SPECIES = ("LM", "CA")
cases = [(n, i) for n in CANDIDATES for (i, fb) in enumerate(load_zero_density(n; file = joinpath(HERE, "CSV", "zero_density.csv")).fallback) if fb]
if isempty(cases)
    println("  no species of the candidates needs the substitute value of Y0+min: nothing to test")
end
for (n, i) in cases
    eos = load_candidate(n)
    zd0 = load_zero_density(n; file = joinpath(HERE, "CSV", "zero_density.csv"))
    base = nothing
    for f in (1.0, 0.8, 1.2)
        y = copy(zd0.Y0min)
        y[i] *= f
        zd = ZeroDensity(zd0.sigma, zd0.eps, y, zd0.fallback)
        param = es_param(eos, zd)
        P = [scaled_point(param, eos, q.p, q.T, q.x, q.eta) for q in pts]
        i1 = findall(q -> q.p == 1e5, pts)
        A = reduce(vcat, permutedims.([design_row(P[k].ss, pts[k].x) for k in i1]))
        a = fit_alphas(A, [P[k].lnYs for k in i1]).alphas
        set_alphas!(param, a)
        model = es_model(eos, param)
        eta = [viscosity(model, q.p, q.T, q.x; phase = :liquid) for q in pts]
        dev = 100 .* (eta ./ [q.eta for q in pts] .- 1)
        row = Dict{String,Any}("candidate" => n, "species" => "$(SPECIES[i])_$n", "factor" => f, "Y0min_used" => y[i])
        for (p, tag) in ((1e5, "1bar"), (50e5, "50bar"))
            row["AARD_$(tag)_pct"] = mean(abs.(dev[[k for k in eachindex(pts) if pts[k].p == p]]))
        end
        for mx in MIXTURES
            k1 = [k for k in eachindex(pts) if pts[k].p == 1e5 && pts[k].label == mx]
            k50 = [k for k in eachindex(pts) if pts[k].p == 50e5 && pts[k].label == mx]
            row["dp_effect_model_$(mx)_pct"] = 100 * mean(eta[k50] ./ eta[k1] .- 1)
        end
        f == 1.0 && (base = eta)
        row["max_rel_change_eta_pct"] = 100 * maximum(abs.(eta ./ base .- 1))
        push!(rows, row)
        @printf("  Y0+min of %s x %.1f = %.6f: AARD 1 bar %.3f %%, 50 bar %.3f %%; pressure effect %s %%; largest change of the viscosity %.3f %%\n",
                row["species"], f, y[i], row["AARD_1bar_pct"], row["AARD_50bar_pct"],
                join([@sprintf("%.3f", row["dp_effect_model_$(mx)_pct"]) for mx in MIXTURES], " / "), row["max_rel_change_eta_pct"])
    end
end
write_rows(joinpath(HERE, "CSV", "fallback_sensitivity.csv"), rows,
           vcat(["candidate", "species", "factor", "Y0min_used", "AARD_1bar_pct", "AARD_50bar_pct"],
                ["dp_effect_model_$(mx)_pct" for mx in MIXTURES], ["max_rel_change_eta_pct"]);
           comments = ["Each species with the substitute Y0+min (fallback = true in CSV/zero_density.csv), its Y0+min multiplied by factor; eight alphas of its candidate fitted again at 1 bar, by tools/sensitivity_fallback.jl",
                       "max_rel_change_eta_pct: largest change of the viscosity at the $(length(pts)) points relative to factor 1",
                       isempty(cases) ? "No species of the candidates needs the substitute value: no rows" : "Species tested: $(join(unique(r["species"] for r in rows), ", "))"])
