# common.jl: paths, readers and the log shared by the figure scripts of the manuscript.
#
# Every script reads only figures/data/ (copied there by prepare_data.jl, with checksums in data/PROVENANCE.csv) and
# writes into figures/ and figures/logs/. Run the scripts with a Julia environment that has PyPlot,
# CSV, DataFrames and Clapeyron (development copy):
#     julia --project=../../entropy_scaling/julia_env scripts/<script>.jl
# from the folder figures/ (any folder works: the paths below are relative to this file).

using CSV, DataFrames, Dates, Printf

const FIGDIR = normpath(joinpath(@__DIR__, ".."))          # manuscript/figures
const DATA = joinpath(FIGDIR, "data")
const LOGS = joinpath(FIGDIR, "logs")
const ROOT = normpath(joinpath(FIGDIR, "..", ".."))        # p03-viscosity (sources of prepare_data.jl only)

const MIXTURES = ["1:1", "1:2"]                             # the mixtures of the manuscript and of data/
const MIXTURES_MS = MIXTURES                                # the same (name kept by the figure scripts)
const XLM = Dict("1:1" => 1 / 2, "1:2" => 1 / 3)            # mole fraction of L-menthol
const SETS = ["B", "D", "E", "A2"]                     # the SAFT-VR Mie parameter sets of the manuscript, in table order
const P_LOW, P_HIGH = 1e5, 50e5                             # 0.1 and 5 MPa (the "1 bar" and "50 bar" runs)

# ------------------------------------------------------------------------------------------------------------- log
const LOGIO = Ref{Union{IOStream,Nothing}}(nothing)
const NCHECK = Ref(0)
const NPASS = Ref(0)

"Start the log figures/logs/<name>.log (overwritten)."
function open_log(name)
    mkpath(LOGS)
    LOGIO[] = open(joinpath(LOGS, name * ".log"), "w")
    NCHECK[] = 0
    NPASS[] = 0
    say("# $(name).jl, run with Julia $(VERSION)")
end

"Print a line and write it to the log."
function say(msg)
    println(msg)
    if LOGIO[] !== nothing
        println(LOGIO[], msg)
        flush(LOGIO[])
    end
end

"Record a check: prints PASS/FAIL with the message."
function check(ok::Bool, msg)
    NCHECK[] += 1
    ok && (NPASS[] += 1)
    say((ok ? "PASS  " : "FAIL  ") * msg)
    return ok
end

"Close the log with the count of checks; error if any check failed."
function close_log()
    say(@sprintf("All checks passed: %s (%d/%d)", NPASS[] == NCHECK[], NPASS[], NCHECK[]))
    LOGIO[] !== nothing && close(LOGIO[])
    LOGIO[] = nothing
    NPASS[] == NCHECK[] || error("some checks failed")
end

# ---------------------------------------------------------------------------------------------------------- readers
"""A CSV file of data/ with '#' comment lines, as a DataFrame. Mixture labels such as 1:1 and 1:2 would be read as
times of day, so any column detected as a time is kept as text."""
readdata(name) = CSV.read(joinpath(DATA, name), DataFrame; comment = "#", typemap = IdDict(Dates.Time => String))

"""
Runs of the laboratory files (raw-rho-data.csv, raw-visc-data.csv): a title row such as `LM1_CA2-50bar,` opens a
run, and each following row holds the temperature in °C and the value. Returns a DataFrame with the columns run,
mixture, x_LM, p_Pa, T_K and value.
"""
function read_runs(path)
    df = DataFrame(run = String[], mixture = String[], x_LM = Float64[], p_Pa = Float64[], T_K = Float64[],
                   value = Float64[])
    run, mix, p = "", "", NaN
    for (k, line) in enumerate(eachline(path))
        k == 1 && continue                                   # header: Temperature (°C),<quantity> (<unit>)
        s = strip(line)
        m = match(r"^LM1_CA([0-9.]+)-([0-9]+)bar,?$", s)
        if m !== nothing
            run = String(s[1:end-(endswith(s, ",") ? 1 : 0)])
            mix = "1:" * m.captures[1]
            p = parse(Float64, m.captures[2]) * 1e5
            continue
        end
        v = split(s, ",")
        if length(v) == 2 && !isempty(v[1]) && !isempty(v[2])
            push!(df, (run, mix, XLM[mix], p, parse(Float64, v[1]) + 273.15, parse(Float64, v[2])))
        end
    end
    return df
end

"T in kelvin rounded to 0.01 K (the data list whole °C)."
tkey(T) = round(T; digits = 2)

# ------------------------------------------------------------------------------------------- data behind the figures
# Each figure records the series that it draws (record!, next to the call that draws them), and save_figure writes them
# to figure_data/<name>.csv (task 9 of the manuscript, 25 November 2026). manuscript/_source/figure_data_xlsx.py turns
# these files into the workbook of the Supporting Information. One block per series:
#   ## <panel> | <series>
#   <column header>,<column header>,...
#   <values, with all their digits>
const FIGDATA = Any[]
const FIGDATA_DIR = joinpath(FIGDIR, "figure_data")

"""Record a series that a figure draws: its panel ("" for a figure of one panel), its name, and its columns as
"quantity (unit)" => values, all of one length."""
function record!(panel::AbstractString, series::AbstractString, cols::Pair...)
    n = length(last(first(cols)))
    all(length(last(c)) == n for c in cols) || error("record!: columns of different lengths in \"$series\"")
    push!(FIGDATA, (String(panel), String(series), [String(first(c)) => collect(last(c)) for c in cols]))
    return nothing
end

csvcell(x::AbstractString) = occursin(r"[,\"\n]", x) ? "\"" * replace(x, "\"" => "\"\"") * "\"" : String(x)
csvcell(x::Real) = isfinite(x) ? string(x) : ""
csvcell(x) = csvcell(string(x))

"Write the series recorded for figure <name> to figure_data/<name>.csv (none: no file) and empty the record."
function write_figdata(name)
    mkpath(FIGDATA_DIR)
    path = joinpath(FIGDATA_DIR, name * ".csv")
    k = length(FIGDATA)
    if k == 0
        isfile(path) && rm(path)
        return 0
    end
    open(path, "w") do io
        println(io, "# Data behind figures/$name.tif: $k series, recorded by the figure scripts of the manuscript")
        for (panel, series, cols) in FIGDATA
            println(io, "## ", panel, " | ", series)
            println(io, join((csvcell(first(c)) for c in cols), ","))
            for i in eachindex(last(cols[1]))
                println(io, join((csvcell(last(c)[i]) for c in cols), ","))
            end
        end
    end
    empty!(FIGDATA)
    return k
end
