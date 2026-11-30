# Extracts the vapor pressure of decanoic acid:menthol 1:1 (deca-men; LM:CA 1:1) of Dietz et al. (2019), SI Table S.3:
# the partial pressures of decanoic acid and menthol and their sum, the total vapor pressure, at 313-373 K.
# Adds a corrected total, in which the decanoic acid partial pressure has an activity coefficient of 0.85 (the mean of
# Xin et al. (2021), the same group and method, for LM:CA 2:1) with the DIPPR 101 vapor pressure of pure decanoic acid
# from the Clapeyron database (Perry's handbook): P_corr = P_men + x_CA 0.85 p°_CA. The activity coefficient of decanoic
# acid implied by the measured partial pressure, P_CA/(x_CA p°_CA), is listed as well.
# The vapor pressure is a complementary check in this folder: it enters neither the fit nor the choice of parameter
# sets. Its limitations are listed in the header of the output file.
#
# Run from this folder (Julia standard library only; needs pdftotext, which comes with Git for Windows):
#   julia tools/extract_dietz.jl [folder of the SI file = ../literature/papers_LMCA] [output file = CSV/dietz2019_psat_LM1_CA1.csv]
# Writes CSV/dietz2019_psat_LM1_CA1.csv.
using Printf

papers = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "..", "..", "literature", "papers_LMCA")
si     = joinpath(papers, "SI-2019-Dietz-Determination-of-the-Total-Vapor.pdf")
dippr  = joinpath(homedir(), ".julia", "dev", "Clapeyron", "database", "Correlations", "saturation_correlations", "dippr101_like.csv")
out    = length(ARGS) >= 2 ? ARGS[2] : joinpath(@__DIR__, "..", "CSV", "dietz2019_psat_LM1_CA1.csv")
x_CA, gamma_CA = 0.5, 0.85
typed_total = [6.6, 32.5, 152.8, 540.9]                           # [Pa], as typed in the to-do, checked below

ok = Bool[]
check(name, cond) = (push!(ok, cond); @printf("  %-70s %s\n", name, cond ? "ok" : "FAILED"))

# ---- SI Table S.3
# an absolute path with forward slashes: pdftotext of Git for Windows fails to open this long file name by a relative
# path or with backslashes
L = strip.(split(read(`pdftotext -raw -enc UTF-8 $(replace(abspath(si), '\\' => '/')) -`, String), '\n'))
i = findfirst(l -> startswith(l, "Table S.3 Partial pressures"), L)
i === nothing && error("Table S.3 not found")
println("Table S.3: ", L[i])
j = i + findfirst(l -> startswith(l, "deca-men "), L[i+1:end])
rows = [parse.(Float64, split(replace(L[j+k], "deca-men " => ""))) for k in 0:3]
for k in 0:3
    println("  ", L[j+k])
end
T, P_ca, P_men, P = (getindex.(rows, c) for c in 1:4)
check("4 rows at 313, 333, 353 and 373 K", T == [313.0, 333.0, 353.0, 373.0])
dsum = P .- (P_ca .+ P_men)
@printf("  total minus the sum of the partial pressures: %s Pa\n", join([@sprintf("%.1f", d) for d in dsum], ", "))
check("total = decanoic acid + menthol, within the rounding except 353 K (0.3 Pa)",
      all(abs.(dsum[[1, 2, 4]]) .<= 0.11) && abs(dsum[3] - 0.3) < 1e-9)
check("totals as typed in the to-do (6.6, 32.5, 152.8, 540.9 Pa)", P == typed_total)

# ---- DIPPR 101 vapor pressure of decanoic acid (CAS 334-48-5)
dl = only(l for l in readlines(dippr) if startswith(l, "334-48-5,"))
A, B, C, D, E = parse.(Float64, split(dl, ",")[3:7])
p_dippr(t) = exp(A + B / t + C * log(t) + D * t^E)
println("DIPPR 101, decanoic acid: ", dl)
pCA = p_dippr.(T)
P_corr = P_men .+ x_CA * gamma_CA .* pCA
g_meas = P_ca ./ (x_CA .* pCA)
for k in eachindex(T)
    @printf("  %.0f K: p°_CA %.2f Pa; gamma_CA from P_CA %.2f; total %.1f Pa, corrected %.1f Pa (%+.1f %%); menthol share %.1f %%\n",
            T[k], pCA[k], g_meas[k], P[k], P_corr[k], 100 * (P_corr[k] / P[k] - 1), 100 * P_men[k] / P[k])
end

io = IOBuffer()
println(io, "# Dietz, C.H.J.T. et al. (2019). Determination of the Total Vapor Pressure of Hydrophobic Deep Eutectic Solvents: Experiments and Perturbed-Chain Statistical Associating Fluid Theory Modeling. ACS Sustainable Chem. Eng. 7, 4047-4057. https://doi.org/10.1021/acssuschemeng.8b05449")
println(io, "# SI Table S.3, deca-men (decanoic acid:menthol 1:1 = LM:CA 1:1): partial pressures and total vapor pressure; extracted by tools/extract_dietz.jl.")
println(io, "# P_total_corr_Pa: P_men + 0.5*0.85*p0_CA, with the DIPPR 101 vapor pressure of decanoic acid (Clapeyron database, dippr101_like.csv) and the activity coefficient 0.85 of Xin et al. (2021, J. Mol. Liq. 325, 115227) for LM:CA 2:1.")
println(io, "# gamma_CA_meas: P_CA/(0.5*p0_CA) implied by the measured decanoic acid partial pressure.")
println(io, "# At 353 K the printed total exceeds the sum of the printed partial pressures by 0.3 Pa; the values are kept as printed.")
println(io, "# Use: complementary check of a phase-equilibrium property only; not in the fit, not in the choice of parameter sets.")
println(io, "# Limitations (see reports/2026-11-10-TODO-SAFTVRMie-map-Bergua-2022.md, Section 1.3):")
println(io, "#  1. indirect: headspace GC-MS peak areas converted to partial pressures with calibrations tied to literature vapor pressures of the pure constituents;")
println(io, "#  2. stated uncertainty 20 %; at 313 K the total (6.6 Pa) is comparable to the standard deviations of the repeats (3.4-20 Pa);")
println(io, "#  3. the decanoic acid partial pressures: see gamma_CA_meas and P_total_corr_Pa below;")
println(io, "#  4. menthol contributes most of the total, so the total mainly tests the menthol partial pressure;")
println(io, "#  5. a temperature error of a few kelvin cannot be ruled out;")
println(io, "#  6. another sample than ours;")
println(io, "#  7. only LM:CA 1:1; 353 and 373 K lie above the temperatures of our density (293-343 K).")
println(io, "T_K,P_CA_Pa,P_men_Pa,P_total_Pa,P_total_corr_Pa,p0_CA_DIPPR_Pa,gamma_CA_meas")
for k in eachindex(T)
    @printf(io, "%.0f,%.1f,%.1f,%.1f,%.2f,%.4f,%.3f\n", T[k], P_ca[k], P_men[k], P[k], P_corr[k], pCA[k], g_meas[k])
end
mkpath(dirname(out))
write(out, String(take!(io)))
println("\nwritten: ", normpath(out))
println("All checks passed: ", all(ok))
