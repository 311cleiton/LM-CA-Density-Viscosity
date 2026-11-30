# Viscosity against temperature from the full fit of each candidate (eight alphas of CSV/es_params.csv, read at 17
# significant digits): LM:CA 1:1 and 1:2 at 1 bar (fitted) and 50 bar (predicted), on a 1 K grid over the temperatures
# of the data, for the figure of the viscosity against temperature (tools/fig_es.py). Evaluated with the package's
# viscosity() and the zero-density reference of CSV/zero_density.csv (with the substitute value where a species has no minimum of Y0+, decision 5).
# Check: at the 36 points of the data, the package reproduces the viscosities of the fit in CSV/es_points.csv.
# Writes CSV/es_curves.csv.
# Run from this folder (after ES_fit.jl):
#   julia --project=julia_env ES_curves.jl > logs/es_curves.log
include(joinpath(@__DIR__, "es_bin_common.jl"))
using Dates

println("================ ES_curves.jl: ", Dates.format(now(), "yyyy-mm-ddTHH:MM:SS"), " ================")
runs = load_visc()
ok = Bool[]
check(name, cond) = (push!(ok, cond); @printf("  %-100s %s\n", name, cond ? "ok" : "FAILED"))

const TGRID = collect(range(293.15, 333.15; length = 41))       # 20-60 °C in steps of 1 K
partab = read_table(joinpath(@__DIR__, "CSV", "es_params.csv"))
pttab = read_table(joinpath(@__DIR__, "CSV", "es_points.csv"))
pcand, pvar = column(partab, "candidate"; T = String), column(partab, "variant"; T = String)
qcand, qvar, qrun = column(pttab, "candidate"; T = String), column(pttab, "variant"; T = String), column(pttab, "run"; T = String)
qp, qT, qx, qeta = column(pttab, "p_Pa"), column(pttab, "T_K"), column(pttab, "x_LM"), column(pttab, "eta_model_mPa_s")

rows = Dict{String,Any}[]
for n in CANDIDATES
    eos = load_candidate(n)
    zd = load_zero_density(n)
    k = only(findall(i -> pcand[i] == n && pvar[i] == "full", eachindex(pcand)))
    a = [column(partab, "$(an)_$(sp)")[k] for sp in ("LM", "CA") for an in ALPHA_NAMES]
    model = es_model(eos, es_param(eos, zd; alphas = a))
    # the points of the fit (1 and 50 bar)
    kq = findall(i -> qcand[i] == n && qvar[i] == "full", eachindex(qcand))
    dev = [abs(1e3 * viscosity(model, qp[i], qT[i], [qx[i], 1 - qx[i]]; phase = :liquid) / qeta[i] - 1) for i in kq]
    check(@sprintf("%-3s the package gives the viscosities of es_points.csv at the %d points (largest relative difference %.1e)",
                   n, length(kq), maximum(dev)), length(kq) == sum(r -> length(r.T), runs) && maximum(dev) < 1e-8)
    for mx in MIXTURES, pbar in (1, 50)
        r = run_of(runs, mx, pbar)
        eta = [1e3 * viscosity(model, r.p, T, r.x; phase = :liquid) for T in TGRID]
        check(@sprintf("%-3s %-5s %2d bar: finite, falling with temperature (%.4f-%.4f mPa s)", n, mx, pbar, eta[end], eta[1]),
              all(isfinite, eta) && all(diff(eta) .< 0))
        for (T, e) in zip(TGRID, eta)
            push!(rows, Dict{String,Any}("candidate" => n, "mixture" => mx, "x_LM" => r.x[1], "p_Pa" => r.p, "T_K" => T,
                                         "eta_model_mPa_s" => e))
        end
    end
end
write_rows(joinpath(@__DIR__, "CSV", "es_curves.csv"), rows, ["candidate", "mixture", "x_LM", "p_Pa", "T_K", "eta_model_mPa_s"];
           comments = ["Viscosity of the full fit of each candidate (eight alphas of es_params.csv; 1 bar fitted, 50 bar predicted) on a 1 K grid, by ES_curves.jl",
                       "EntropyScaling 0.4.1 viscosity(model, p, T, x; phase = :liquid); zero-density reference of zero_density.csv"])
println("written CSV/es_curves.csv ($(length(rows)) rows)")
println("All checks passed: ", all(ok), " (", count(ok), "/", length(ok), ")")
