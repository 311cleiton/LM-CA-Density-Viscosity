# Viscosity of LM:CA (L-menthol + capric acid): our data in raw-visc.xlsx vs the literature in lit_visc_data.jl
# (Deepika 2022 and Bergua 2022). Compares at the temperatures that our data and a literature table share,
# without interpolation, as relative deviation (RD) and average absolute relative deviation (AARD), and writes
# comp-lit-visc.xlsx.
#
# Usage, from the data/viscosity folder:
#   julia comp_visc_lit.jl

using Dates
using Printf

# XLSX.jl is loaded from the side environment xlsx_env/, so the packages of the main project stay as they are
xlsx_env = joinpath(@__DIR__, "xlsx_env")
xlsx_env in LOAD_PATH || push!(LOAD_PATH, xlsx_env)
import XLSX

println(now())

# -------------------------
# Settings
# -------------------------
in_file  = joinpath(@__DIR__, "raw-visc.xlsx")        # our data (only read)
out_file = joinpath(@__DIR__, "comp-lit-visc.xlsx")   # the comparison (rewritten on every run)
T0       = 273.15                                     # K at 0 °C
T_tol    = 0.005                                      # K: a tabulated temperature this close to ours is the same temperature
isfile(in_file) || error("$(basename(in_file)) not found")

# -------------------------
# Literature data (sources, lit): T in K and viscosity in mPa·s, as tabulated in the papers
# -------------------------
include(joinpath(@__DIR__, "lit_visc_data.jl"))

# -------------------------
# Our data: one sheet per run (every sheet but README and Species), with the headers "Temperature (°C)"
# and "Viscosity (mPa·s)" in A1:B1, the values from row 2 down, and the compound and pressure (bar) in E1:E2
# -------------------------
xf_in    = XLSX.readxlsx(in_file)
all_runs = filter(s -> !(s in ("README", "Species")), XLSX.sheetnames(xf_in))

function read_ours(xf, run)
    sh = xf[run]
    (sh["A1"], sh["B1"]) == ("Temperature (°C)", "Viscosity (mPa·s)") ||
        error("$run: headers '$(sh["A1"])' and '$(sh["B1"])', expected 'Temperature (°C)' and 'Viscosity (mPa·s)'")
    endswith(run, "-$(sh["E2"])bar") || error("$run: pressure $(sh["E2"]) bar in E2 does not match the sheet name")
    T = Float64[]; visc = Float64[]
    for r in XLSX.eachrow(sh)
        r[1] isa Real || continue                                     # header row
        push!(T, r[1]); push!(visc, r[2])
    end
    return (; T, visc, compound = sh["E1"], p_bar = sh["E2"])
end
ours   = Dict(r => read_ours(xf_in, r) for r in all_runs)
absent = setdiff(unique(l.run for l in lit), all_runs)
isempty(absent) || error("literature given for runs that are not in $(basename(in_file)): $(join(absent, ", "))")

# -------------------------
# Matching temperatures: both tables give T to 0.01 K, so a tabulated temperature is ours when the two agree
# within T_tol (half the last digit). Literature values are used as tabulated, never interpolated.
# -------------------------
same_T(T_K, T_tab) = abs(T_tab - T_K) < T_tol

function lit_index(src, T_C)   # index of the value tabulated at our temperature T_C (°C), or nothing
    k = findall(t -> same_T(T_C + T0, t), src.T_K)
    length(k) > 1 && error("$(src.source), $(src.table): $(length(k)) tabulated temperatures match $T_C °C")
    return isempty(k) ? nothing : only(k)
end

# -------------------------
# Relative deviation with the literature value as reference:
#   RD = 100·(η_ours − η_lit)/η_lit (%),  ARD = |RD|,
#   AARD = mean of ARD and mean RD = mean of RD, over the N temperatures where the source has a value
# -------------------------
results = map(unique(l.run for l in lit)) do run
    o = ours[run]
    cols = map(filter(l -> l.run == run, lit)) do src
        k     = [lit_index(src, T) for T in o.T]
        v_lit = [i === nothing ? nothing : src.visc[i] for i in k]
        RD    = [v === nothing ? nothing : 100 * (vo - v) / v for (vo, v) in zip(o.visc, v_lit)]
        (; src, k, v_lit, RD)
    end
    (; run, ours = o, cols)
end

function stats(R, c)   # nothing if no temperature is compared
    i = findall(d -> d !== nothing, c.RD)
    isempty(i) && return nothing
    rd = Float64[c.RD[j] for j in i]
    return (n = length(rd), aard = sum(abs, rd) / length(rd), max = maximum(abs, rd), mean = sum(rd) / length(rd),
            T = R.ours.T[i], below = count(<(0), rd), above = count(>(0), rd))
end

# -------------------------
# Scale for the comparison: Deepika 2022 against Bergua 2022 (Bergua as reference) at our temperatures where
# both have a value, and how many of those temperatures have our value between the two
# -------------------------
spread = map(results) do R
    dk = only(c for c in R.cols if c.src.source == "Deepika 2022")
    bg = only(c for c in R.cols if c.src.source == "Bergua 2022")
    i  = findall(j -> dk.v_lit[j] !== nothing && bg.v_lit[j] !== nothing, eachindex(R.ours.T))
    d  = [100 * (dk.v_lit[j] - bg.v_lit[j]) / bg.v_lit[j] for j in i]
    inside = count(j -> min(dk.v_lit[j], bg.v_lit[j]) <= R.ours.visc[j] <= max(dk.v_lit[j], bg.v_lit[j]), i)
    (run = R.run, n = length(i), aard = sum(abs, d) / length(d), mean = sum(d) / length(d), inside, T = R.ours.T[i])
end

compared = [R.run for R in results]
not_compared = map(filter(r -> !(r in compared), all_runs)) do r
    compound = first(split(r, "-"))                                   # "LM1_CA1.5-50bar" -> "LM1_CA1.5"
    reason = any(l -> startswith(l.run, compound * "-"), lit) ?
        "No literature above atmospheric pressure (all literature data at 0.1 MPa)" :
        "No literature for this composition"
    (; run = r, reason)
end

fmtn(x)   = isinteger(x) ? string(Int(x)) : string(x)
listT(T)  = join(fmtn.(T), ", ")
decs(res) = max(0, round(Int, -log10(res)))                           # 0.01 -> 2, 0.001 -> 3
lit_range(l) = @sprintf("%.2f–%.2f K, %d points", minimum(l.T_K), maximum(l.T_K), length(l.T_K))
T_all = sort(unique(vcat([o.T for o in values(ours)]...)))

# -------------------------
# Console summary
# -------------------------
for R in results
    println("\n", R.run, "    literature viscosity (mPa·s) / RD (%)")
    @printf("%9s %10s", "T (degC)", "visc"); foreach(c -> @printf("  %20s", c.src.source), R.cols); println()
    for i in eachindex(R.ours.T)
        @printf("%9.1f %10.4f", R.ours.T[i], R.ours.visc[i])
        foreach(c -> c.v_lit[i] === nothing ? @printf("  %20s", "not in table") :
                                              @printf("  %10.3f / %+7.2f", c.v_lit[i], c.RD[i]), R.cols)
        println()
    end
    for c in R.cols
        s = stats(R, c)
        println("   ", rpad(c.src.source * ":", 15), s === nothing ? "no temperature to compare" :
                @sprintf("AARD = %.2f %%, mean RD = %+.2f %%, max ARD %.2f %% (N = %d at %s degC)", s.aard, s.mean, s.max, s.n, listT(s.T)))
    end
end
println()
for s in spread
    @printf("%s: Deepika 2022 vs Bergua 2022 at %s degC: AARD %.2f %%, mean RD %+.2f %%; ours between the two at %d of %d\n",
            s.run, listT(s.T), s.aard, s.mean, s.inside, s.n)
end
println("Not compared: ", join(["$(nc.run) ($(nc.reason))" for nc in not_compared], "; "))

# -------------------------
# Excel output: README, Summary, one sheet per compared run, Literature.
# RD, ARD, mean RD and AARD are written unrounded (shown with 2 decimals), so each ARD column averages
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
rdfmt = "+0.00;-0.00;0.00"
pct   = "0.00"
nfmt(d) = d == 0 ? "0" : "0." * "0"^d                                 # 2 -> "0.00": shows 6.00, not 6
visc_fmt(src) = nfmt(decs(src.visc_res))

isfile(out_file) && rm(out_file)
XLSX.openxlsx(out_file, mode="w") do xf
    # ---- README
    rd = xf[1]
    XLSX.rename!(rd, "README")
    wr!(rd, 1, 1, "Viscosity of LM:CA (L-menthol + capric acid): our data vs Deepika 2022 and Bergua 2022"; bold=true, size=14)
    readme = [
        "Generated"    => "$(Dates.format(now(), "yyyy-mm-dd HH:MM")) by comp_visc_lit.jl",
        "Our data"     => "$(basename(in_file)) (only read): $(length(all_runs)) runs, LM:CA 1:1, 1:1.5 and 1:2 at 1 and 50 bar, $(fmtn(first(T_all)))–$(fmtn(last(T_all))) °C",
        "Literature"   => "Deepika 2022 and Bergua 2022, both at 0.1 MPa (see Sources). Both cover our 1 bar runs of LM:CA 1:1 and 1:2",
        "Compared at"  => "Our temperatures that the literature table also lists. Literature values are used as tabulated, without interpolation",
        "Same T"       => "Both tables give T to 0.01 K: a tabulated temperature is ours when the two agree within 0.005 K",
        "RD"           => "Relative deviation 100·(η_ours − η_lit)/η_lit in %, with the literature value as reference. Negative: ours is less viscous than the source at the same T",
        "ARD"          => "|RD|",
        "AARD"         => "Average absolute relative deviation (100/N)·Σ|η_ours − η_lit|/η_lit in %: the mean of the ARD column over the N compared temperatures",
        "Mean RD"      => "Mean of RD over the same N temperatures: the average offset. It equals ±AARD when every RD has the same sign",
        "not in table" => "The source has no value at this temperature: the row is not compared",
        "Units"        => "Temperature in °C (literature tables in K; T(°C) = T(K) − 273.15); viscosity η in mPa·s; RD, ARD and AARD in %",
    ]
    row = 3
    for (k, v) in readme
        wr!(rd, row, 1, k; bold=true); wr!(rd, row, 2, v); row += 1
    end

    notes = String[]
    for R in results, c in R.cols
        miss = R.ours.T[[v === nothing for v in c.v_lit]]
        isempty(miss) || push!(notes, "$(R.run) vs $(c.src.source) ($(c.src.table)): no literature value at $(listT(miss)) °C.")
    end
    gaps = ["$(l.source), $(l.table): $(l.gap)" for l in lit if !isempty(l.gap)]
    isempty(gaps) || push!(notes, "Gaps in the tables: " * join(gaps, "; ") * ".")
    for s in spread
        push!(notes, @sprintf("Scale for %s: Deepika 2022 and Bergua 2022 differ from each other by an AARD of %.2f %% (mean RD %+.2f %%, Bergua as reference) at the %d temperatures of ours where both have a value (%s °C). Ours lies between the two at %s.",
                              s.run, s.aard, s.mean, s.n, listT(s.T), s.inside == s.n ? "all $(s.n)" : "$(s.inside) of them"))
    end
    append!(notes, [
        "Menthol: L-menthol in our data (Species sheet of $(basename(in_file))) and in both papers.",
        "Water: neither paper reports the water content of its samples, and $(basename(in_file)) does not give ours.",
    ])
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
        wr!(rd, row, 2, "Uncertainty: " * sources[name].unc); row += 1
    end
    wr!(rd, row, 1, "Selection"; bold=true)
    wr!(rd, row, 2, "Literature-data-for-comparison-LM-CA-and-TBACl-CA.docx (PAPERS folder) names these two papers as the most complete datasets for LM:CA 1:1 and 1:2"); row += 1

    row += 1
    wr!(rd, row, 1, "Not compared"; bold=true, size=12); row += 1
    for nc in not_compared
        wr!(rd, row, 1, nc.run; bold=true); wr!(rd, row, 2, nc.reason); row += 1
    end

    row += 1
    wr!(rd, row, 1, "Sheets"; bold=true, size=12); row += 1
    sheets = vcat(["Summary" => "N, AARD, maximum ARD and mean RD per run and literature source"],
                  [R.run => "η, RD and ARD row by row against $(join([c.src.source for c in R.cols], ", ", " and ")); N, mean RD and AARD below the table" for R in results],
                  ["Literature" => "Every literature value used, as tabulated, and the temperature of ours it is compared with"])
    for (k, v) in sheets
        wr!(rd, row, 1, k; bold=true); wr!(rd, row, 2, v); row += 1
    end
    XLSX.setColumnWidth(rd, "A:A"; width=18)
    XLSX.setColumnWidth(rd, "B:B"; width=150)

    # ---- Summary
    sm = XLSX.addsheet!(xf, "Summary")
    hdr = ["Our run", "Literature source", "Literature table", "Compared at (°C)", "N",
           "AARD (%)", "Max ARD (%)", "Mean RD (%)", "Comment", "Uncertainty stated by the source"]
    foreach(j -> wr!(sm, 1, j, hdr[j]; bold=true), eachindex(hdr))
    row = 2
    for R in results, c in R.cols
        s = stats(R, c)
        wr!(sm, row, 1, R.run); wr!(sm, row, 2, c.src.source)
        wr!(sm, row, 3, "$(c.src.table); $(lit_range(c.src))")
        if s === nothing
            wr!(sm, row, 4, "none"); wr!(sm, row, 5, 0)
            foreach(j -> wr!(sm, row, j, "n/a"), 6:8)
            wr!(sm, row, 9, "The source has no value at our temperatures")
        else
            wr!(sm, row, 4, listT(s.T)); wr!(sm, row, 5, s.n)
            wr!(sm, row, 6, s.aard; fmt=pct); wr!(sm, row, 7, s.max; fmt=pct); wr!(sm, row, 8, s.mean; fmt=rdfmt)
            wr!(sm, row, 9, s.below == s.n ? "Ours less viscous at all $(s.n) temperatures" :
                            s.above == s.n ? "Ours more viscous at all $(s.n) temperatures" :
                            "Ours less viscous at $(s.below) and more viscous at $(s.above) of the $(s.n) temperatures")
        end
        wr!(sm, row, 10, sources[c.src.source].unc)
        row += 1
    end
    XLSX.setColumnWidth(sm, "A:B"; width=18)
    XLSX.setColumnWidth(sm, "C:C"; width=60)
    XLSX.setColumnWidth(sm, "D:D"; width=36)
    XLSX.setColumnWidth(sm, "E:E"; width=6)
    XLSX.setColumnWidth(sm, "F:H"; width=13)
    XLSX.setColumnWidth(sm, "I:I"; width=68)
    XLSX.setColumnWidth(sm, "J:J"; width=70)
    XLSX.freezePanes(sm, "A2")

    # ---- One sheet per compared run: per source, its viscosity, RD and ARD; N, mean RD and AARD below
    for R in results
        sh = XLSX.addsheet!(xf, R.run)
        hdr = ["Temperature T (°C)", "η ours (mPa·s)"]
        foreach(c -> push!(hdr, "$(c.src.source) η (mPa·s)", "$(c.src.source) RD (%)", "$(c.src.source) ARD (%)"), R.cols)
        foreach(j -> wr!(sh, 1, j, hdr[j]; bold=true), eachindex(hdr))
        n = length(R.ours.T)
        for i in 1:n
            wr!(sh, i + 1, 1, R.ours.T[i]; fmt="0.0")
            wr!(sh, i + 1, 2, R.ours.visc[i]; fmt="0.0000")
            for (k, c) in enumerate(R.cols)
                j = 3k                                                # literature viscosity; RD in j + 1, ARD in j + 2
                if c.v_lit[i] === nothing
                    wr!(sh, i + 1, j, "not in table"); wr!(sh, i + 1, j + 1, "n/a"); wr!(sh, i + 1, j + 2, "n/a")
                else
                    wr!(sh, i + 1, j, c.v_lit[i]; fmt=visc_fmt(c.src))
                    wr!(sh, i + 1, j + 1, c.RD[i]; fmt=rdfmt)
                    wr!(sh, i + 1, j + 2, abs(c.RD[i]); fmt=pct)
                end
            end
        end
        wr!(sh, n + 3, 1, "Over the compared rows"; bold=true)
        for (k, c) in enumerate(R.cols)                               # N under η, mean RD under RD, AARD under ARD
            s = stats(R, c); j = 3k
            wr!(sh, n + 3, j, "N"; bold=true); wr!(sh, n + 3, j + 1, "Mean RD (%)"; bold=true); wr!(sh, n + 3, j + 2, "AARD (%)"; bold=true)
            if s === nothing
                wr!(sh, n + 4, j, 0); wr!(sh, n + 4, j + 1, "n/a"); wr!(sh, n + 4, j + 2, "n/a")
            else
                wr!(sh, n + 4, j, s.n); wr!(sh, n + 4, j + 1, s.mean; bold=true, fmt=rdfmt); wr!(sh, n + 4, j + 2, s.aard; bold=true, fmt=pct)
            end
        end
        dc = length(hdr) + 2                                          # details to the right of the table
        o = R.ours
        details = ["Our data" => "$(basename(in_file)) > $(R.run) ($(o.compound), $(o.p_bar) bar)",
                   "RD"       => "100·(η_ours − η_lit)/η_lit (negative: ours less viscous)",
                   "ARD"      => "|RD|",
                   "N"        => "Number of rows where the source has a value",
                   "Mean RD"  => "Mean of the RD column over those rows",
                   "AARD"     => "Mean of the ARD column over those rows"]
        foreach(c -> push!(details, c.src.source => "$(c.src.table); $(lit_range(c.src))"), R.cols)
        for (i, (k, v)) in enumerate(details)
            wr!(sh, i, dc, k; bold=true); wr!(sh, i, dc + 1, v)
        end
        XLSX.setColumnWidth(sh, "A:A"; width=21)
        XLSX.setColumnWidth(sh, "B:B"; width=16)
        XLSX.setColumnWidth(sh, "C:$(col(length(hdr)))"; width=24)
        XLSX.setColumnWidth(sh, "$(col(dc)):$(col(dc))"; width=14)
        XLSX.freezePanes(sh, "A2")
    end

    # ---- Literature: every literature value, as tabulated, and the temperature of ours it is compared with
    lt = XLSX.addsheet!(xf, "Literature")
    hdr = ["Source", "Table", "Mixture as named in the paper", "Compared with", "T as tabulated (K)", "T (°C)",
           "η (mPa·s)", "Compared at our T (°C)"]
    foreach(j -> wr!(lt, 1, j, hdr[j]; bold=true), eachindex(hdr))
    row = 2
    for l in lit
        for (t, v) in zip(l.T_K, l.visc)
            wr!(lt, row, 1, l.source); wr!(lt, row, 2, l.table); wr!(lt, row, 3, l.note); wr!(lt, row, 4, l.run)
            wr!(lt, row, 5, t; fmt="0.00"); wr!(lt, row, 6, round(t - T0; digits=4); fmt="0.00")
            wr!(lt, row, 7, v; fmt=visc_fmt(l))
            i = findfirst(T -> same_T(T + T0, t), ours[l.run].T)
            wr!(lt, row, 8, i === nothing ? "not compared" : ours[l.run].T[i]; fmt=i === nothing ? nothing : "0.0")
            row += 1
        end
    end
    XLSX.setColumnWidth(lt, "A:A"; width=14)
    XLSX.setColumnWidth(lt, "B:B"; width=31)
    XLSX.setColumnWidth(lt, "C:C"; width=40)
    XLSX.setColumnWidth(lt, "D:D"; width=15)
    XLSX.setColumnWidth(lt, "E:E"; width=19)
    XLSX.setColumnWidth(lt, "F:F"; width=9)
    XLSX.setColumnWidth(lt, "G:G"; width=11)
    XLSX.setColumnWidth(lt, "H:H"; width=23)
    XLSX.freezePanes(lt, "A2")
end
println("\nComparison written to $out_file ($(length(results) + 3) sheets)")
