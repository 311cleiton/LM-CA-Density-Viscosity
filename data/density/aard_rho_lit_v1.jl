using Dates
using Printf

# XLSX.jl is loaded from a small side environment (xlsx_env/ next to this script), so that adding
# it does not change the packages of the main project. To recreate it, from this folder:
#   julia --project=xlsx_env -e 'using Pkg; Pkg.add("XLSX")'
xlsx_env = joinpath(@__DIR__, "xlsx_env")
xlsx_env in LOAD_PATH || push!(LOAD_PATH, xlsx_env)
import XLSX

print(now())
print("\n")

# -------------------------
# Settings
# -------------------------
raw_file = joinpath(@__DIR__, "raw-rho-data.csv")       # our density data (input, only read)
out_file = joinpath(@__DIR__, "aard-lit-exp-rho.xlsx")  # AARD comparison (rewritten on every run)
T_tol    = 0.005   # K: a literature temperature this close to one of ours is the same temperature

include(joinpath(@__DIR__, "read_rho_data.jl"))         # read_rho, fmtn, mixture_label
include(joinpath(@__DIR__, "lit_rho_data.jl"))          # sources, lit, not_used, lit_notes

runs = read_rho(raw_file)
all_runs = [r.name for r in runs]
absent = setdiff(unique(l.run for l in lit), all_runs)
isempty(absent) || error("literature given for runs that are not in $(basename(raw_file)): $(join(absent, ", "))")

# -------------------------
# Literature densities in kg/m³, rounded to the precision of their table (0.896 g/cm³ -> 896 kg/m³)
# -------------------------
factor = Dict("g/cm3" => 1000.0, "kg/m3" => 1.0)
decimals(v) = maximum(length(last(split(string(x), '.'))) for x in v)   # decimals of the table, from its values
function in_kgm3(l)
    d = max(decimals(l.rho) - round(Int, log10(factor[l.unit])), 0)
    return round.(l.rho .* factor[l.unit], digits=d), d
end

# -------------------------
# Relative deviation at the temperatures that our data and a literature table share, with the
# literature value as reference:
#   RD = 100·(rho_ours - rho_lit)/rho_lit (%),  ARD = |RD|,  AARD = mean ARD over N temperatures
# Literature values are used as tabulated, never interpolated: temperatures that a table does not
# list are not compared.
# -------------------------
results = map(unique(l.run for l in lit)) do name
    ours = only(r for r in runs if r.name == name)
    cols = map(filter(l -> l.run == name, lit)) do src
        rho_kg, dec = in_kgm3(src)
        k_lit = [findfirst(t -> abs(t - (T + 273.15)) < T_tol, src.T_K) for T in ours.T]
        v_lit = [k === nothing ? nothing : rho_kg[k] for k in k_lit]
        RD    = [v === nothing ? nothing : 100 * (vo - v) / v for (vo, v) in zip(ours.rho, v_lit)]
        (; src, rho_kg, dec, v_lit, RD)
    end
    (; name, ours, cols)
end

function stats(R, c)   # over the temperatures with a literature value; nothing if there are none
    i = findall(!isnothing, c.RD)
    isempty(i) && return nothing
    ard = [abs(c.RD[k]) for k in i]
    return (n = length(i), aard = sum(ard) / length(ard), max = maximum(ard), T = R.ours.T[i],
            below = count(k -> c.RD[k] < 0, i), above = count(k -> c.RD[k] > 0, i))
end

compared = [R.name for R in results]
not_compared = map(filter(r -> !(r in compared), all_runs)) do r
    compound = first(split(r, "-"))                            # "LM1_CA1.5-1bar" -> "LM1_CA1.5"
    reason = any(l -> startswith(l.run, compound * "-"), lit) ?
        "No literature above atmospheric pressure (all literature data at 0.1 MPa)" :
        "No literature for this composition"
    (; run = r, reason)
end

listT(T) = join(fmtn.(T), ", ")
lit_range(l) = @sprintf("%.1f-%.1f °C, %d points", minimum(l.T_K) - 273.15, maximum(l.T_K) - 273.15, length(l.T_K))
T_ours = sort(unique(vcat([r.T for r in runs]...)))

for R in results
    println("\n", R.name, "    literature density (kg/m3) / RD (%)")
    @printf("%9s %8s", "T (degC)", "rho"); foreach(c -> @printf("  %24s", c.src.source), R.cols); println()
    for i in eachindex(R.ours.T)
        @printf("%9.1f %8.2f", R.ours.T[i], R.ours.rho[i])
        for c in R.cols
            if c.v_lit[i] === nothing
                @printf("  %24s", "not in table")
            else
                @printf("  %14.2f / %+7.3f", c.v_lit[i], c.RD[i])
            end
        end
        println()
    end
    for c in R.cols
        s = stats(R, c)
        println("   ", rpad(c.src.source * ":", 20), s === nothing ? "no temperature to compare" :
                @sprintf("AARD = %.3f %% (max ARD %.3f %%; N = %d at %s degC)", s.aard, s.max, s.n, listT(s.T)))
    end
end
println("\nNot compared: ", join(["$(nc.run) ($(nc.reason))" for nc in not_compared], "; "))

# -------------------------
# Excel output: README, Summary, one sheet per compared run, Literature data
# RD, ARD and AARD are written unrounded (shown with 3 decimals), so each ARD column averages
# exactly to the AARD below it.
# -------------------------
col(c) = string(Char('A' + c - 1))
function wr!(sh, r, c, v; bold=false, size=10, fmt=nothing)   # write one cell, Arial font
    ref = "$(col(c))$r"
    sh[ref] = v
    XLSX.setFont(sh, ref; name="Arial", size=size, bold=bold)
    fmt === nothing || XLSX.setFormat(sh, ref; format=fmt)
    return nothing
end
rdfmt = "+0.000;-0.000;0.000"
pct   = "0.000"
decfmt(d) = d == 0 ? "0" : "0." * "0"^d                         # literature values with the decimals of their table

isfile(out_file) && rm(out_file)
XLSX.openxlsx(out_file, mode="w") do xf
    # ---- README
    rd = xf[1]
    XLSX.rename!(rd, "README")
    wr!(rd, 1, 1, "Density: our measurements vs literature, as average absolute relative deviation (AARD)"; bold=true, size=14)
    readme = [
        "Generated"    => "$(Dates.format(now(), "yyyy-mm-dd HH:MM")) by aard_rho_lit_v1.jl",
        "Our data"     => "$(basename(raw_file)): densities measured at $(fmtn(first(T_ours)))-$(fmtn(last(T_ours))) °C, " *
                          "runs $(join(all_runs, ", "))",
        "Literature"   => "$(length(unique(l.source for l in lit))) papers in PAPERS/LM with tabulated LM:CA densities at several temperatures, all at 0.1 MPa (see Sources)",
        "Compared at"  => "Our temperatures that the literature table also lists. Literature values are used as tabulated (converted to kg/m³), without interpolation; values at other temperatures are not used",
        "RD"           => "Relative deviation 100·(ρ_ours − ρ_lit)/ρ_lit in %, with the literature value as reference. Negative: ours is less dense than the source at the same T",
        "ARD"          => "|RD|. Each ARD column of a run sheet averages to the AARD below it",
        "AARD"         => "Average absolute relative deviation (100/N)·Σ|ρ_ours − ρ_lit|/ρ_lit in %, over the N temperatures where the source has a value",
        "not in table" => "The source has no value at this temperature: the row is not compared (RD and ARD n/a)",
        "Units"        => "Temperature in °C (literature tables in K; T(°C) = T(K) − 273.15); density ρ in kg/m³ (values tabulated in g/cm³ multiplied by 1000); RD, ARD and AARD in %",
    ]
    row = 3
    for (k, v) in readme
        wr!(rd, row, 1, k; bold=true); wr!(rd, row, 2, v); row += 1
    end

    notes = String[]
    for R in results, c in R.cols
        miss = R.ours.T[[v === nothing for v in c.v_lit]]
        isempty(miss) || push!(notes, "$(R.name) vs $(c.src.source) ($(c.src.table)): no literature value at $(listT(miss)) °C.")
    end
    gaps = ["$(l.source), $(l.table): $(l.gap)" for l in lit if !isempty(l.gap)]
    isempty(gaps) || push!(notes, "Gaps in the tables: " * join(gaps, "; ") * ".")
    append!(notes, lit_notes)
    row += 1
    wr!(rd, row, 1, "Notes"; bold=true, size=12); row += 1
    for n in notes
        wr!(rd, row, 2, n); row += 1
    end

    row += 1
    wr!(rd, row, 1, "Sources"; bold=true, size=12); row += 1
    for name in unique(l.source for l in lit)
        wr!(rd, row, 1, name; bold=true); wr!(rd, row, 2, sources[name].ref); row += 1
        wr!(rd, row, 2, sources[name].info); row += 1
    end

    row += 1
    wr!(rd, row, 1, "Papers not used"; bold=true, size=12); row += 1
    for (k, v) in not_used
        wr!(rd, row, 1, k; bold=true); wr!(rd, row, 2, v); row += 1
    end

    row += 1
    wr!(rd, row, 1, "Not compared"; bold=true, size=12); row += 1
    for nc in not_compared
        wr!(rd, row, 1, nc.run; bold=true); wr!(rd, row, 2, nc.reason); row += 1
    end

    row += 1
    wr!(rd, row, 1, "Sheets"; bold=true, size=12); row += 1
    sheets = vcat(["Summary" => "N, AARD and maximum ARD per run and literature source"],
                  [R.name => "ρ, RD and ARD row by row against $(join([c.src.source for c in R.cols], ", ", " and ")); AARD and N below each ARD column" for R in results],
                  ["Literature data" => "All literature values used, as tabulated and in kg/m³"])
    for (k, v) in sheets
        wr!(rd, row, 1, k; bold=true); wr!(rd, row, 2, v); row += 1
    end
    XLSX.setColumnWidth(rd, "A:A"; width=24)
    XLSX.setColumnWidth(rd, "B:B"; width=110)

    # ---- Summary
    sm = XLSX.addsheet!(xf, "Summary")
    hdr = ["Our run", "Literature source", "Literature table", "Compared at (°C)", "N",
           "AARD (%)", "Max ARD (%)", "Comment"]
    foreach(j -> wr!(sm, 1, j, hdr[j]; bold=true), eachindex(hdr))
    row = 2
    for R in results, c in R.cols
        s = stats(R, c)
        wr!(sm, row, 1, R.name); wr!(sm, row, 2, c.src.source)
        wr!(sm, row, 3, "$(c.src.table); $(lit_range(c.src))")
        if s === nothing
            wr!(sm, row, 4, "none"); wr!(sm, row, 5, 0)
            wr!(sm, row, 6, "n/a"); wr!(sm, row, 7, "n/a")
            wr!(sm, row, 8, "The source has no value at our temperatures")
        else
            wr!(sm, row, 4, listT(s.T)); wr!(sm, row, 5, s.n)
            wr!(sm, row, 6, s.aard; fmt=pct); wr!(sm, row, 7, s.max; fmt=pct)
            wr!(sm, row, 8, s.below == s.n ? "Ours less dense than this source at every compared temperature" :
                            s.above == s.n ? "Ours denser than this source at every compared temperature" :
                            "Ours less dense at $(s.below) and denser at $(s.above) of the $(s.n) temperatures")
        end
        row += 1
    end
    XLSX.setColumnWidth(sm, "A:B"; width=18)
    XLSX.setColumnWidth(sm, "C:C"; width=62)
    XLSX.setColumnWidth(sm, "D:D"; width=40)
    XLSX.setColumnWidth(sm, "E:E"; width=6)
    XLSX.setColumnWidth(sm, "F:G"; width=13)
    XLSX.freezePanes(sm, "A2")

    # ---- One sheet per compared run: per source, its density, RD and ARD; AARD and N below the ARD column
    for R in results
        sh = XLSX.addsheet!(xf, R.name)
        hdr = ["Temperature T (°C)", "ρ ours (kg/m³)"]
        foreach(c -> push!(hdr, "$(c.src.source) - ρ (kg/m³)", "$(c.src.source) - RD (%)", "$(c.src.source) - ARD (%)"), R.cols)
        foreach(j -> wr!(sh, 1, j, hdr[j]; bold=true), eachindex(hdr))
        n = length(R.ours.T)
        for i in 1:n
            wr!(sh, i + 1, 1, R.ours.T[i]; fmt="0.0")
            wr!(sh, i + 1, 2, R.ours.rho[i]; fmt="0.00")
            for (k, c) in enumerate(R.cols)
                j = 3k                                        # literature density; RD in j + 1, ARD in j + 2
                if c.v_lit[i] === nothing
                    wr!(sh, i + 1, j, "not in table"); wr!(sh, i + 1, j + 1, "n/a"); wr!(sh, i + 1, j + 2, "n/a")
                else
                    wr!(sh, i + 1, j, c.v_lit[i]; fmt=decfmt(c.dec))
                    wr!(sh, i + 1, j + 1, c.RD[i]; fmt=rdfmt)
                    wr!(sh, i + 1, j + 2, abs(c.RD[i]); fmt=pct)
                end
            end
        end
        for (k, c) in enumerate(R.cols)                       # AARD and N, labelled in the RD column
            s = stats(R, c); j = 3k + 2
            wr!(sh, n + 3, j - 1, "AARD (%)"; bold=true)
            s === nothing ? wr!(sh, n + 3, j, "n/a"; bold=true) : wr!(sh, n + 3, j, s.aard; bold=true, fmt=pct)
            wr!(sh, n + 4, j - 1, "N"; bold=true)
            wr!(sh, n + 4, j, s === nothing ? 0 : s.n)
        end
        dc = length(hdr) + 2                                  # details to the right of the table
        details = ["Our data" => "$(basename(raw_file)), $(R.name) (lines $(first(R.ours.line))-$(last(R.ours.line)))",
                   "Mixture"  => "$(mixture_label(R.ours)) (molar ratio), $(fmtn(R.ours.P)) bar",
                   "RD"       => "100·(ρ_ours − ρ_lit)/ρ_lit (negative: ours less dense)",
                   "ARD"      => "|RD|",
                   "AARD"     => "Mean of the ARD column (row $(n + 3)); N = number of rows in it"]
        foreach(c -> push!(details, c.src.source => "$(c.src.table); $(lit_range(c.src))"), R.cols)
        for (i, (k, v)) in enumerate(details)
            wr!(sh, i, dc, k; bold=true); wr!(sh, i, dc + 1, v)
        end
        XLSX.setColumnWidth(sh, "A:B"; width=19)
        XLSX.setColumnWidth(sh, "C:$(col(length(hdr)))"; width=24)
        XLSX.setColumnWidth(sh, "$(col(dc)):$(col(dc))"; width=14)
        XLSX.freezePanes(sh, "A2")
    end

    # ---- Literature data, as tabulated and in kg/m³
    ld = XLSX.addsheet!(xf, "Literature data")
    hdr = ["Our run", "Source", "Values from", "T (K)", "T (°C)", "ρ as tabulated", "Unit", "ρ (kg/m³)"]
    foreach(j -> wr!(ld, 1, j, hdr[j]; bold=true), eachindex(hdr))
    row = 2
    for R in results, c in R.cols, i in eachindex(c.src.T_K)
        l = c.src
        wr!(ld, row, 1, l.run); wr!(ld, row, 2, l.source); wr!(ld, row, 3, l.table)
        wr!(ld, row, 4, l.T_K[i]; fmt="0.00")
        wr!(ld, row, 5, round(l.T_K[i] - 273.15, digits=2); fmt="0.00")
        wr!(ld, row, 6, l.rho[i]; fmt=decfmt(decimals(l.rho)))
        wr!(ld, row, 7, l.unit == "g/cm3" ? "g/cm³" : "kg/m³")
        wr!(ld, row, 8, c.rho_kg[i]; fmt=decfmt(c.dec))
        row += 1
    end
    XLSX.setColumnWidth(ld, "A:B"; width=18)
    XLSX.setColumnWidth(ld, "C:C"; width=42)
    XLSX.setColumnWidth(ld, "D:H"; width=15)
    XLSX.freezePanes(ld, "A2")
end
println("\nAARD written to $out_file ($(length(results) + 3) sheets)")
