# Copies the viscosity runs of our raw-visc.xlsx (data/viscosity/raw-visc.xlsx, only read) to CSV/raw-visc-data.csv, in the
# block layout of data/density/raw-rho-data.csv: the header "Temperature (°C),Viscosity (mPa·s)", then one block per run (a
# "," row, the run title "<name>,", one row per point). The values are written as read; nothing is converted or rounded.
# Checks: each run sheet has the header "Temperature (°C)" / "Viscosity (mPa·s)", its compound and pressure match the
# README sheet, the number of points equals "Points used", and the temperatures rise from row to row.
# Only the runs of LM:CA 1:1 and 1:2 are copied. The viscosity serves only to check whether the samples of Bergua et al. (2022) match ours (tools/sample_check.jl).
# Run from this folder:
#   julia --project=xlsx_env tools/extract_visc.jl
using XLSX
using Printf

xlsx_file = joinpath(@__DIR__, "..", "..", "data", "viscosity", "raw-visc.xlsx")
out_file  = joinpath(@__DIR__, "..", "CSV", "raw-visc-data.csv")

xf = XLSX.readxlsx(xlsx_file)
readme = xf["README"]
# README rows 4.. : sheet, compound, pressure (bar), points used
runs = []
r = 4
while true
    name = readme[XLSX.CellRef(r, 1)]
    (name === missing || name === nothing) && break
    push!(runs, (sheet = String(name), compound = String(readme[XLSX.CellRef(r, 2)]),
                 P = Float64(readme[XLSX.CellRef(r, 3)]), n = Int(readme[XLSX.CellRef(r, 4)])))
    global r += 1
end
isempty(runs) && error("README sheet: no runs listed from row 4")
# only LM:CA 1:1 and 1:2, the two mixtures of the manuscript (refit plan reports/2026-11-17-TODO-refit-LM-CA-1-1-and-1-2.md)
filter!(r -> startswith(r.sheet, "LM1_CA1-") || startswith(r.sheet, "LM1_CA2-"), runs)
length(runs) == 4 || error("expected the 1 and 50 bar runs of LM:CA 1:1 and 1:2")

lines = ["Temperature (°C),Viscosity (mPa·s)"]
for run in runs
    sh = xf[run.sheet]
    sh[XLSX.CellRef(1, 1)] == "Temperature (°C)" && sh[XLSX.CellRef(1, 2)] == "Viscosity (mPa·s)" ||
        error("$(run.sheet): unexpected header in A1:B1")
    sh[XLSX.CellRef(1, 5)] == run.compound || error("$(run.sheet): compound in E1 differs from README")
    Float64(sh[XLSX.CellRef(2, 5)]) == run.P || error("$(run.sheet): pressure in E2 differs from README")
    Int(sh[XLSX.CellRef(3, 5)]) == run.n || error("$(run.sheet): points used in E3 differ from README")
    T, eta = Float64[], Float64[]
    k = 2
    while true
        t = sh[XLSX.CellRef(k, 1)]
        (t === missing || t === nothing) && break
        push!(T, Float64(t)); push!(eta, Float64(sh[XLSX.CellRef(k, 2)]))
        k += 1
    end
    length(T) == run.n || error("$(run.sheet): $(length(T)) points, README says $(run.n)")
    issorted(T) && allunique(T) || error("$(run.sheet): temperatures must rise from row to row")
    push!(lines, ",", run.sheet * ",")
    for i in eachindex(T)
        push!(lines, string(T[i]) * "," * string(eta[i]))
    end
    @printf("%-16s %-12s %5.0f bar  %d points  %.2f-%.2f °C  %.4f-%.4f mPa·s\n", run.sheet, run.compound, run.P,
            length(T), extrema(T)..., extrema(eta)...)
end
mkpath(dirname(out_file))
open(out_file, "w") do io
    for l in lines
        print(io, l, "\n")
    end
end
println("written: ", normpath(out_file))
