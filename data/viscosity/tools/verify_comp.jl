# Checks comp_visc_lit.jl and comp-lit-visc.xlsx. Re-runs the script (this rewrites the workbook), then
#   1. compares the literature values in lit_visc_data.jl with the values extracted from the papers (lit_extract.jl)
#   2. reads raw-visc.xlsx a second way, from the sheet XML without XLSX.jl, and compares it with what the script read
#   3. recomputes every RD, AARD and mean RD a second way, and the numbers of the scale notes
#   4. reads the workbook back
#
# Usage, from the data/viscosity folder:
#   julia tools/verify_comp.jl [PAPERS folder]

include(joinpath(@__DIR__, "lit_extract.jl"))          # literature(); TAR, unesc
raw_before = read(joinpath(@__DIR__, "..", "raw-visc.xlsx"))
include(joinpath(@__DIR__, "..", "comp_visc_lit.jl"))
println("\n================ VERIFICATION: comp_visc_lit.jl ================")
papers = isempty(ARGS) ? PAPERS : ARGS[1]
allok  = true
mean(x) = sum(x) / length(x)

# 1. literature values in lit_visc_data.jl vs the papers
extracted = literature(papers)
println("1. literature values in lit_visc_data.jl vs the papers:")
for l in lit
    x = only(e for e in extracted if (e.run, e.source, e.table) == (l.run, l.source, l.table))
    same = x.T_K == l.T_K && x.visc == l.visc
    gaps = isempty(x.not_given) ? isempty(l.gap) : all(t -> occursin(@sprintf("%.2f", t), l.gap), x.not_given)
    grid = all(t -> abs(100t - round(100t)) < 1e-6, l.T_K) && all(v -> abs(v / l.visc_res - round(v / l.visc_res)) < 1e-6, l.visc)
    global allok &= same && gaps && grid
    println("   ", rpad("$(l.source), $(l.table)", 44), same ? "identical ($(length(l.T_K)) points)" : "DIFFERENT",
            gaps ? "" : "; gap note does not match the table", grid ? "" : "; values off the stated resolution")
end
oneforone = Set((e.run, e.source, e.table) for e in extracted) == Set((l.run, l.source, l.table) for l in lit)
global allok &= oneforone
println("   lit_visc_data.jl holds exactly the series that lit_extract.jl reads: $oneforone")

# 2. raw-visc.xlsx read from its XML (shared strings, workbook relations, sheet cells), without XLSX.jl
function xlsx_cells(file)   # Dict(sheet name => Dict(cell reference => String or Float64))
    mktempdir() do dir
        cp(file, joinpath(dir, "x.zip"))
        run(`$TAR -xf $(joinpath(dir, "x.zip")) -C $dir`)
        rd(p) = read(joinpath(dir, p), String)
        attr(el, a) = match(Regex("\\b$a=\"([^\"]*)\""), el).captures[1]
        ss = isfile(joinpath(dir, "xl", "sharedStrings.xml")) ?
            [unesc(join(t.captures[1] for t in eachmatch(r"<t(?: [^>]*)?>(.*?)</t>"s, si.match)))
             for si in eachmatch(r"<si>.*?</si>"s, rd("xl/sharedStrings.xml"))] : String[]
        rels = Dict(attr(m.match, "Id") => attr(m.match, "Target") for m in eachmatch(r"<Relationship [^>]*>", rd("xl/_rels/workbook.xml.rels")))
        out = Dict{String,Dict{String,Any}}()
        for m in eachmatch(r"<sheet [^>]*>", rd("xl/workbook.xml"))
            target = rels[attr(m.match, "r:id")]
            path = startswith(target, "/") ? target[2:end] : "xl/" * target
            cells = Dict{String,Any}()
            for c in eachmatch(r"<c ([^>]*?)(?:/>|>(.*?)</c>)"s, rd(path))
                c.captures[2] === nothing && continue
                ref = attr("<c " * c.captures[1], "r")
                t   = occursin("t=\"", c.captures[1]) ? attr("<c " * c.captures[1], "t") : "n"
                if t == "inlineStr"
                    cells[ref] = unesc(join(x.captures[1] for x in eachmatch(r"<t(?: [^>]*)?>(.*?)</t>"s, c.captures[2])))
                else
                    v = match(r"<v>(.*?)</v>"s, c.captures[2])
                    v === nothing && continue
                    cells[ref] = t == "s" ? ss[parse(Int, v.captures[1]) + 1] : t in ("str", "e") ? unesc(v.captures[1]) : parse(Float64, v.captures[1])
                end
            end
            out[unesc(attr(m.match, "name"))] = cells
        end
        out
    end
end
raw = xlsx_cells(in_file)
println("2. $(basename(in_file)) read from its XML:")
for run in all_runs
    c = raw[run]; o = ours[run]
    rows = sort([parse(Int, k[2:end]) for k in keys(c) if startswith(k, "A") && c[k] isa Float64])
    T = [c["A$r"] for r in rows]; v = [c["B$r"] for r in rows]
    ok = (c["A1"], c["B1"]) == ("Temperature (°C)", "Viscosity (mPa·s)") && rows == 2:length(rows)+1 && T == o.T && v == o.visc
    global allok &= ok
    println("   ", rpad(run, 17), ok ? "same $(length(T)) points as the script read ($(fmtn(first(T)))–$(fmtn(last(T))) °C)" : "DIFFERENT")
end
println("   other sheets: ", join(setdiff(keys(raw), all_runs), ", "), "; input file unchanged by the script: ",
        read(in_file) == raw_before ? "yes" : "NO")
global allok &= read(in_file) == raw_before

# 3. RD, AARD and mean RD again: our values from the XML read, literature from the papers, temperatures
#    matched as whole hundredths of a kelvin. Also the AARD with our value as the reference, to show how
#    much that choice matters.
println("3. RD, AARD and mean RD recomputed:")
ckey(T_C) = round(Int, 100 * T_C) + 27315                            # our T (°C) in hundredths of a kelvin
rows_of(run) = sort([parse(Int, k[2:end]) for k in keys(raw[run]) if startswith(k, "A") && raw[run][k] isa Float64])
for R in results, c in R.cols
    x  = only(e for e in extracted if (e.run, e.source) == (R.run, c.src.source))
    at = Dict(round(Int, 100 * t) => v for (t, v) in zip(x.T_K, x.visc))
    rd = Float64[]; ard_ours = Float64[]
    for r in rows_of(R.run)
        T, vo = raw[R.run]["A$r"], raw[R.run]["B$r"]
        v = get(at, ckey(T), nothing)
        v === nothing && continue
        push!(rd, (vo / v - 1) * 100); push!(ard_ours, abs(1 - v / vo) * 100)
    end
    mine = Float64[d for d in c.RD if d !== nothing]
    s = stats(R, c)
    d = length(rd) == length(mine) ? maximum(abs.(rd .- mine)) : Inf
    ok = d < 1e-9 && length(rd) == s.n && abs(mean(abs.(rd)) - s.aard) < 1e-9 && abs(mean(rd) - s.mean) < 1e-9
    global allok &= ok
    @printf("   %-13s vs %-13s N = %d, max RD difference %.1e; AARD %.4f %% (script %.4f %%), mean RD %+.4f %% (script %+.4f %%); with our value as reference AARD %.4f %%\n",
            R.run, c.src.source, length(rd), d, mean(abs.(rd)), s.aard, mean(rd), s.mean, mean(ard_ours))
end
for s in spread   # Deepika vs Bergua at our temperatures, and how many of ours lie between them, from the papers and the XML read
    x  = Dict(e.source => Dict(round(Int, 100 * t) => v for (t, v) in zip(e.T_K, e.visc)) for e in extracted if e.run == s.run)
    c  = raw[s.run]
    both = [(ckey(c["A$r"]), c["B$r"]) for r in rows_of(s.run) if haskey(x["Deepika 2022"], ckey(c["A$r"])) && haskey(x["Bergua 2022"], ckey(c["A$r"]))]
    d  = [(x["Deepika 2022"][k] / x["Bergua 2022"][k] - 1) * 100 for (k, _) in both]
    inside = count(((k, vo),) -> min(x["Deepika 2022"][k], x["Bergua 2022"][k]) <= vo <= max(x["Deepika 2022"][k], x["Bergua 2022"][k]), both)
    ok = length(d) == s.n && abs(mean(abs.(d)) - s.aard) < 1e-9 && abs(mean(d) - s.mean) < 1e-9 && inside == s.inside
    global allok &= ok
    @printf("   scale note, %s: Deepika vs Bergua N = %d, AARD %.4f %% (script %.4f %%), mean RD %+.4f %% (script %+.4f %%), ours between the two at %d (script %d)\n",
            s.run, length(d), mean(abs.(d)), s.aard, mean(d), s.mean, inside, s.inside)
end

# 4. the workbook
XLSX.openxlsx(out_file) do xf
    names = XLSX.sheetnames(xf)
    ok = names == ["README", "Summary", [R.run for R in results]..., "Literature"]
    println("4. sheets: ", join(names, " | "), ok ? "" : "  UNEXPECTED")
    summary = [[r[c] for c in 1:10] for r in XLSX.eachrow(xf["Summary"])][2:end]
    for v in summary
        println("   Summary: ", join([x === missing ? "" : x isa AbstractFloat ? @sprintf("%.4f", x) : string(x) for x in v[[1, 2, 5, 6, 7, 8]]], " | "), " | ", v[9])
    end
    ok &= length(summary) == sum(length(R.cols) for R in results)
    for R in results
        s = xf[R.run]; n = length(R.ours.T)
        ok &= [s[i, 1] for i in 2:n+1] == R.ours.T && [s[i, 2] for i in 2:n+1] == R.ours.visc
        for (k, c) in enumerate(R.cols)
            j = 3k; st = stats(R, c)
            sm = only(v for v in summary if v[1] == R.run && v[2] == c.src.source)
            vl = [s[i, j] isa Real ? Float64(s[i, j]) : nothing for i in 2:n+1]
            rd = [s[i, j + 1] isa Real ? Float64(s[i, j + 1]) : nothing for i in 2:n+1]
            ard = Float64[s[i, j + 2] for i in 2:n+1 if s[i, j + 2] isa Real]
            ok &= vl == c.v_lit && rd == c.RD && ard == [abs(d) for d in c.RD if d !== nothing] &&
                  abs(mean(ard) - s[n + 4, j + 2]) < 1e-12 && s[n + 4, j + 2] == sm[6] == st.aard &&
                  s[n + 4, j + 1] == sm[8] == st.mean && length(ard) == s[n + 4, j] == sm[5] && sm[7] == st.max
        end
    end
    println("   run sheets hold our values and the literature, RD and ARD of the script; each ARD column averages to the AARD below it; N, mean RD and AARD match the Summary: $ok")
    lt = [[r[c] for c in 1:8] for r in XLSX.eachrow(xf["Literature"])][2:end]
    want = [(l.source, l.table, l.run, t, v) for l in lit for (t, v) in zip(l.T_K, l.visc)]
    okl = [(r[1], r[2], r[4], Float64(r[5]), Float64(r[7])) for r in lt] == want
    for R in results, c in R.cols
        okl &= count(r -> r[1] == c.src.source && r[4] == R.run && r[8] isa Real, lt) == stats(R, c).n
    end
    println("   Literature sheet: $(length(lt)) values, the same as lit_visc_data.jl, and as many marked compared as the N of each source: $okl")
    global allok &= ok && okl
    println("   README notes:")
    on = false
    for r in XLSX.eachrow(xf["README"])
        r[1] === "Notes" && (on = true; continue)
        r[1] === "Sources" && break
        on && r[2] !== missing && println("     ", r[2])
    end
end
println("\nAll checks passed: $allok")
