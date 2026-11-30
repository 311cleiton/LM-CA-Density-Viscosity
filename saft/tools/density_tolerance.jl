# The density tolerance compared with the uncertainty of our density measurement (decisions 4 and 12 of the to-do).
#
# Our densities (../data/density/raw-rho-data.csv) were measured with an Anton Paar DMA 4200 M at 1 bar (instrument named by
# the authors on 12 November 2026). The specifications below are those of the manufacturer's product page,
# https://www.anton-paar.com/corp-en/products/details/density-meter-dmatm-4200-m/ (read on 12 November 2026). The page
# states that they are "valid under ideal measuring and sample conditions only (at ambient pressure)", and that the
# repeatability and the reproducibility are standard deviations according to ISO 5725. The instrument has a full-range
# viscosity correction at ambient pressure.
#
# For a deviation u (kg/m³) at every point, the density objective is S_u = sum over the mixtures of mean((u/rho)²).
# S_u/S_ref says how the tolerance S_ref of PE_bin_density.jl compares with the instrument. The script counts the fits of
# PE_bin_density.jl within each S_u, and computes two benchmarks from the data alone:
#   - a polynomial in T for each mixture (degree 2 and 3): the scatter of each temperature scan about a smooth curve;
#   - one curve for all mixtures (no composition dependence, exact otherwise): what the composition dependence of
#     our density contributes to S.
# Run from this folder, after PE_bin_density.jl:
#   julia --project=julia_env tools/density_tolerance.jl
# Writes CSV/density_tolerance.csv.
include(joinpath(@__DIR__, "..", "bin_common.jl"))
csv(f) = joinpath(@__DIR__, "..", "CSV", f)

data  = load_density()
ref   = read_table(csv("fits_ref_noassoc.csv"))
tab   = read_table(csv("fits_12param.csv"))
Sr    = column(ref, "S")
S12   = column(tab, "S")
kref  = argmin(map(s -> isfinite(s) ? s : Inf, Sr))
S_ref = Sr[kref]
nmix  = length(data)
all(d -> d.T == data[1].T, data) || error("the mixtures are not at the same temperatures")

# ---- the data
println("our density at 1 bar:")
slopes = [(d.rho[end] - d.rho[1]) / (d.T[end] - d.T[1]) for d in data]
for (d, s) in zip(data, slopes)
    @printf("  %-10s %2d points, %.2f-%.2f kg/m3, mean %.2f kg/m3; mean slope %.4f kg/m3/K\n", d.label, length(d.T),
            minimum(d.rho), maximum(d.rho), sum(d.rho) / length(d.rho), s)
end
for k in 2:nmix
    println("  ", data[1].label, " minus ", data[k].label, " at ", join([@sprintf("%.0f", T) for T in data[1].T], ", "), " K: ",
            join([@sprintf("%.2f", a - b) for (a, b) in zip(data[1].rho, data[k].rho)], ", "), " kg/m3")
end

# ---- the same deviation u at every point
S_of(u)    = sum(sum(abs2, u ./ d.rho) / length(d.rho) for d in data)
aard_of(u) = 100 * sum(sum(u ./ d.rho) for d in data) / sum(length(d.rho) for d in data)
slope = sum(abs, slopes) / nmix
spec = [("resolution 0.00001 g/cm3", 0.01),
        ("temperature repeatability 0.01 K times the mean slope", 0.01 * slope),
        ("temperature accuracy 0.03 K times the mean slope", 0.03 * slope),
        ("repeatability s.d. 0.00005 g/cm3", 0.05),
        ("reproducibility s.d. 0.0001 g/cm3", 0.1),
        ("accuracy 0.0002 g/cm3", 0.2)]
within(S) = (count(<=(S), S12), count(<=(S), filter(isfinite, Sr)))
rows = Vector{Tuple{String,Float64,Float64,Float64,Int,Int}}()
n12, nr = within(S_ref)
push!(rows, ("S_ref: best fit without association", NaN, S_ref, column(ref, "AARD_pct")[kref], n12, nr))
for (nm, u) in spec
    S = S_of(u)
    push!(rows, ("DMA 4200 M " * nm, u, S, aard_of(u), within(S)...))
end

# ---- benchmarks from the data alone
function poly_S(deg)
    S, rms, aard = 0.0, Float64[], 0.0
    for d in data
        t = (d.T .- sum(d.T) / length(d.T)) ./ 25
        A = hcat([t .^ k for k in 0:deg]...)
        f = A * (A \ d.rho)
        S += sum(abs2, f ./ d.rho .- 1) / length(d.rho)
        aard += 100 * sum(abs.(f ./ d.rho .- 1)) / length(d.rho) / nmix
        push!(rms, sqrt(sum(abs2, f .- d.rho) / length(d.rho)))
    end
    return S, rms, aard
end
println("\nbenchmarks from the data alone:")
for deg in (2, 3)
    S, rms, aard = poly_S(deg)
    @printf("  polynomial of degree %d in T for each mixture: S = %.3e = %.2f S_ref, AARD %.4f %%; rms %s kg/m3\n", deg, S,
            S / S_ref, aard, join([@sprintf("%.4f", x) for x in rms], ", "))
    push!(rows, ("polynomial of degree $deg in T for each mixture", NaN, S, aard, within(S)...))
end
R  = hcat([d.rho for d in data]...)                                          # temperatures x mixtures
c  = [sum(1 ./ R[j, :]) / sum(1 ./ R[j, :] .^ 2) for j in axes(R, 1)]        # minimizes sum over mixtures of (c/rho - 1)²
E  = c ./ R .- 1
S0 = sum(sum(abs2, E[:, k]) / size(R, 1) for k in axes(R, 2))
a0 = 100 * sum(abs, E) / length(E)
@printf("  one curve for all mixtures (no composition dependence): S = %.3e = %.2f S_ref, AARD %.4f %% (%s %%); max |deviation| %.3f kg/m3\n",
        S0, S0 / S_ref, a0, join([@sprintf("%.4f", 100 * sum(abs, E[:, k]) / size(R, 1)) for k in axes(R, 2)], ", "), maximum(abs.(c .- R)))
push!(rows, ("one curve for all mixtures (no composition dependence)", NaN, S0, a0, within(S0)...))

# ---- summary
@printf("\nS_ref = %.4e (AARD %.4f %%); fits of PE_bin_density.jl: %d with 12 parameters, %d without association\n",
        S_ref, rows[1][4], length(S12), count(isfinite, Sr))
@printf("%-62s %8s %11s %8s %9s %13s %15s\n", "criterion", "u kg/m3", "S", "S/S_ref", "AARD %", "12-param in", "no-assoc in")
for r in rows
    @printf("%-62s %8.4f %11.3e %8.2f %9.4f %13d %15d\n", r[1], r[2], r[3], r[3] / S_ref, r[4], r[5], r[6])
end
open(csv("density_tolerance.csv"), "w") do io
    println(io, "# DMA 4200 M (Anton Paar product page, read 12 November 2026): valid under ideal measuring and sample conditions at ambient pressure; s.d. according to ISO 5725")
    println(io, "# u: the same deviation at every point; AARD_pct: of u for the instrument rows, of the curve for the benchmarks, of the fit for S_ref")
    println(io, "# within: fits of CSV/fits_12param.csv (", length(S12), ") and CSV/fits_ref_noassoc.csv (", count(isfinite, Sr), ") with S at most the S of the row")
    println(io, "criterion,u_kg_m3,S,S_over_S_ref,AARD_pct,fits_12param_within,fits_noassoc_within")
    for r in rows
        @printf(io, "%s,%.4f,%.4e,%.4f,%.5f,%d,%d\n", r[1], r[2], r[3], r[3] / S_ref, r[4], r[5], r[6])
    end
end
println("written: CSV/density_tolerance.csv")
