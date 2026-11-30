# Reader for raw-rho-data.csv (a copy of data/density/read_rho_data.jl), included by bin_common.jl.
# Layout: the header "Temperature (°C),Density (kg/m³)", then one block per run: a title row
# "<A><nA>_<B><nB>-<P>bar," (e.g. "LM1_CA1.5-1bar," = LM:CA 1:1.5 at 1 bar), one row per point,
# and a "," row between blocks. All points are used.

function read_rho(file)
    rows = [strip.(split(rstrip(l, '\r'), ',')) for l in readlines(file)]
    hdr  = [lstrip(c, '﻿') for c in rows[1]]
    length(hdr) >= 2 && startswith(hdr[1], "Temperature") && occursin("°C", hdr[1]) &&
        startswith(hdr[2], "Density") && occursin("kg/m", hdr[2]) ||
        error("$(basename(file)): expected the header 'Temperature (°C),Density (kg/m³)'")
    runs = []
    run  = nothing
    for i in 2:length(rows)
        a = rows[i][1]; b = length(rows[i]) >= 2 ? rows[i][2] : ""
        isempty(a) && isempty(b) && continue                          # separator row
        m = match(r"^([A-Za-z]+)([\d.]+)_([A-Za-z]+)([\d.]+)-([\d.]+)bar$", a)
        if m !== nothing && isempty(b)                                # title row: a new run starts
            run = (name = String(a), A = String(m[1]), nA = parse(Float64, m[2]),
                   B = String(m[3]), nB = parse(Float64, m[4]), P = parse(Float64, m[5]),
                   line = Int[], T = Float64[], rho = Float64[])
            push!(runs, run)
        else                                                          # data row
            t, v = tryparse(Float64, a), tryparse(Float64, b)
            (run === nothing || t === nothing || v === nothing) &&
                error("$(basename(file)), line $i: cannot read '$a' | '$b' as a run title or as two numbers")
            push!(run.line, i); push!(run.T, t); push!(run.rho, v)
        end
    end
    isempty(runs) && error("$(basename(file)): no runs found")
    for r in runs
        length(r.T) >= 2 || error("$(r.name): fewer than 2 points")
        issorted(r.T) && allunique(r.T) || error("$(r.name): temperatures must rise from row to row")
    end
    allunique(r.name for r in runs) || error("$(basename(file)): a run name appears twice")
    return runs
end

fmtn(x) = isinteger(x) ? string(Int(x)) : string(x)                          # 1.0 -> "1", 1.5 -> "1.5"
mixture_label(r) = "$(r.A):$(r.B) $(fmtn(r.nA)):$(fmtn(r.nB))"               # "LM:CA 1:1.5"
