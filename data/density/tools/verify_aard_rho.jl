# Checks aard_rho_lit_v1.jl and aard-lit-exp-rho.xlsx. Re-runs the script (this rewrites the workbook),
# compares the literature values in lit_rho_data.jl with the values extracted from the papers
# (lit_extract_rho.jl), recomputes every RD and AARD a second way, and reads the workbook back.
#
# Usage, from the data/density folder:
#   julia tools/verify_aard_rho.jl [PAPERS folder]

include(joinpath(@__DIR__, "lit_extract_rho.jl"))          # literature(): values read from the papers
include(joinpath(@__DIR__, "..", "aard_rho_lit_v1.jl"))
println("\n================ VERIFICATION: aard_rho_lit_v1.jl ================")

# 1. literature values in lit_rho_data.jl vs the papers: values, units, and the gaps noted for each table
extracted = literature(isempty(ARGS) ? PAPERS : ARGS[1])
println("1. literature values in lit_rho_data.jl vs the papers:")
for l in lit
    x = only(e for e in extracted if (e.run, e.source, e.table) == (l.run, l.source, l.table))
    same = x.T_K == l.T_K && x.rho == l.rho && x.unit == l.unit
    gaps = isempty(x.not_given) ? isempty(l.gap) : all(t -> occursin(string(t), l.gap), x.not_given)
    println("   ", rpad("$(l.source), $(l.table)", 56), same ? "identical ($(length(l.T_K)) points, $(l.unit))" : "DIFFERENT",
            gaps ? "" : "   GAP NOTE DOES NOT MATCH $(x.not_given)")
end

# 2. RD and AARD again: raw-rho-data.csv read with a regex instead of read_rho, literature values from the
#    papers converted to kg/m³ without rounding, temperatures matched as whole hundredths of a kelvin.
#    Also the AARD with our value as the reference (denominator), to show how much that choice matters.
function csv_blocks(file)
    blocks = Dict{String,Vector{Tuple{Float64,Float64}}}(); name = ""
    for l in eachline(file)
        t = match(r"^\s*([^,\d][^,]*bar)\s*,\s*$", l)
        if t !== nothing
            name = t[1]; blocks[name] = Tuple{Float64,Float64}[]
        else
            p = match(r"^\s*(-?[\d.]+)\s*,\s*(-?[\d.]+)\s*$", l)
            p === nothing || push!(blocks[name], (parse(Float64, p[1]), parse(Float64, p[2])))
        end
    end
    return blocks
end
mean(x) = sum(x) / length(x)
function check_recompute()
    blocks = csv_blocks(raw_file); ok = true
    println("2. RD and AARD recomputed:")
    println("   runs in $(basename(raw_file)): ", join(["$k ($(length(v)) points)" for (k, v) in sort(collect(blocks))], ", "))
    for R in results, c in R.cols
        x  = only(e for e in extracted if (e.run, e.source) == (R.name, c.src.source))
        at = Dict(round(Int, 100 * t) => v * (x.unit == "g/cm3" ? 1000 : 1) for (t, v) in zip(x.T_K, x.rho))
        rd = Float64[]; ours_ref = Float64[]
        for (T, ρ) in blocks[R.name]
            v = get(at, round(Int, 100 * T) + 27315, nothing)
            v === nothing && continue
            push!(rd, (ρ / v - 1) * 100); push!(ours_ref, abs(1 - v / ρ) * 100)
        end
        mine = Float64[d for d in c.RD if d !== nothing]
        s = stats(R, c)
        d = length(rd) == length(mine) ? maximum(abs.(rd .- mine)) : Inf
        ok &= d < 1e-9 && length(rd) == s.n && abs(mean(abs.(rd)) - s.aard) < 1e-9
        @printf("   %-13s vs %-13s %2d RD values, max difference %.1e; AARD %.4f %% (script %.4f %%, N = %d); with our value as reference %.4f %%\n",
                R.name, c.src.source, length(rd), d, mean(abs.(rd)), s.aard, s.n, mean(ours_ref))
    end
    println("   all agree with the script: $ok")
end
check_recompute()

# 3. the workbook
function check_workbook()
    XLSX.openxlsx(out_file) do xf
        println("3. sheets: ", join(XLSX.sheetnames(xf), " | "))
        summary = [[r[c] for c in 1:8] for r in XLSX.eachrow(xf["Summary"])]
        for v in summary
            println("   Summary: ", join([x === missing ? "" : x isa AbstractFloat ? @sprintf("%.4f", x) : string(x) for x in v[1:7]], " | "))
        end
        good = true
        for R in results
            s = xf[R.name]; n = length(R.ours.T)
            good &= [s[i + 1, 1] for i in 1:n] == R.ours.T && [s[i + 1, 2] for i in 1:n] == R.ours.rho
            for (k, c) in enumerate(R.cols)
                j = 3k + 2                                    # ARD column
                nums = Float64[s[i, j] for i in 2:n+1 if s[i, j] isa Real]
                sm = only(v for v in summary if v[1] == R.name && v[2] == c.src.source)
                good &= abs(mean(nums) - s[n + 3, j]) < 1e-12 && s[n + 3, j] == sm[6] &&
                        length(nums) == s[n + 4, j] == sm[5]
            end
        end
        println("   our values in every run sheet match raw-rho-data.csv, each ARD column averages to the AARD below it, and both match the Summary: $good")
        nl = count(r -> r[4] isa Real, XLSX.eachrow(xf["Literature data"]))
        println("   Literature data rows: $nl (expected $(sum(length(l.T_K) for l in lit)))")
        for section in ("Notes", "Papers not used", "Not compared")
            println("   README, $section:")
            on = false
            for r in XLSX.eachrow(xf["README"])
                if r[1] isa AbstractString && r[2] === missing             # a section title
                    on = r[1] == section; continue
                end
                on && println("     ", r[1] === missing ? "" : "$(r[1]): ", r[2])
            end
        end
    end
end
check_workbook()
