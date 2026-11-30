# Extract the literature viscosities in lit_visc_data.jl from the original papers:
#   Deepika 2022, Table 9 (article PDF, read with pdftotext -layout): Men:DA 0.50:0.50 (LM:CA 1:1) and 0.33:0.67 (1:2)
#   Bergua 2022, SI Table S10 (supporting-information .docx, read with dump_docx.jl): [Men:Dec] (1:1) and (1:2)
# The two sources are the most complete datasets for LM:CA 1:1 and 1:2 according to
# PAPERS/Literature-data-for-comparison-LM-CA-and-TBACl-CA.docx.
# Prints each series, the points the tables leave out, and the vectors typed into lit_visc_data.jl.
#
# Usage, from the data/viscosity folder:  julia tools/lit_extract.jl [PAPERS folder]
# Needs pdftotext on the PATH (it comes with Git for Windows); also used by tools/verify_comp.jl.

include(joinpath(@__DIR__, "dump_docx.jl"))     # docx_lines

const PAPERS    = "PAPERS"   # the folder of the papers (local copies, not in this repository)
const DEEPIKA   = "LM/2022-Deepika-Water-Miscibility-Surface-Tension-Density-and-Dynamic-Viscosity-of-Hydrophobic-Deep-Eutectic-Solvents-Composed-of-Capric-Acid-Menthol-and-Thymol.pdf"
const BERGUA_SI = "LM/SI-2022-Bergua-L-menthol-based-eutectic-solvents-Characterization-and-application-in-the-removal-of-drugs-from-water.docx"
const SELECTION = "Literature-data-for-comparison-LM-CA-and-TBACl-CA.docx"

# Deepika 2022, Table 9: one row of the Men:DA block, e.g. "0.50:0.50  20.41  15.92 ..."; "n.d." entries are skipped
function deepika_table9(pdf, ratio)
    lines = split(read(`pdftotext -layout -enc UTF-8 $pdf -`, String), '\n')
    i = findfirst(l -> occursin("Table 9. Dynamic Viscosity", l), lines)
    h = i + findfirst(l -> occursin("T/K =", l), lines[i+1:end])                       # temperature header
    T = [parse(Float64, m.captures[1]) for m in eachmatch(r"T/K = ([\d.]+)", lines[h])]
    s = h + findfirst(l -> strip(l) == "Men:DA", lines[h+1:end])                      # Men:DA block ...
    e = s + findfirst(l -> occursin(r"^\s*[A-Za-z]+:[A-Za-z]+\s*$", l), lines[s+1:end]) # ... up to Thy:DA
    row = only(l for l in lines[s+1:e-1] if startswith(strip(l), ratio))
    tok = split(strip(row))[2:end]
    length(tok) == length(T) || error("Deepika Table 9, $ratio: $(length(tok)) entries for $(length(T)) temperatures")
    v = tryparse.(Float64, tok); keep = v .!== nothing
    return (T_K = T[keep], visc = Float64.(v[keep]), not_given = T[.!keep])
end

# Bergua 2022, SI Table S10: block "[Men:Dec] (1:1)" etc.; T in the first column, η in the column headed η
function bergua_tableS10(docx, ratio)
    lines = docx_lines(docx)
    i  = findfirst(l -> startswith(l, "Table S10."), lines)
    t0 = i + findfirst(l -> startswith(l, "[TABLE"), lines[i+1:end])
    cells(l) = strip.(split(split(l, ": ", limit=2)[2], " | "))
    jv = only(j for (j, h) in enumerate(cells(lines[t0+1])) if startswith(h, "η"))
    s  = t0 + findfirst(l -> occursin("[Men:Dec] ($ratio)", l), lines[t0+1:end])
    T = Float64[]; visc = Float64[]; not_given = Float64[]
    for l in lines[s+1:end]
        (occursin("[Men:Dec]", l) || startswith(l, "[END TABLE")) && break
        c = cells(l); t = parse(Float64, c[1])
        v = length(c) >= jv ? tryparse(Float64, c[jv]) : nothing
        v === nothing ? push!(not_given, t) : (push!(T, t); push!(visc, v))
    end
    return (T_K = T, visc = visc, not_given = not_given)
end

# All series used in the comparison, keyed like the entries of lit_visc_data.jl
function literature(papers = PAPERS)
    dk, bg = joinpath(papers, DEEPIKA), joinpath(papers, BERGUA_SI)
    return [
        merge((run = "LM1_CA1-1bar", source = "Deepika 2022", table = "Table 9, Men:DA 0.50:0.50"),     deepika_table9(dk, "0.50:0.50")),
        merge((run = "LM1_CA1-1bar", source = "Bergua 2022",  table = "SI Table S10, [Men:Dec] (1:1)"), bergua_tableS10(bg, "1:1")),
        merge((run = "LM1_CA2-1bar", source = "Deepika 2022", table = "Table 9, Men:DA 0.33:0.67"),     deepika_table9(dk, "0.33:0.67")),
        merge((run = "LM1_CA2-1bar", source = "Bergua 2022",  table = "SI Table S10, [Men:Dec] (1:2)"), bergua_tableS10(bg, "1:2")),
    ]
end

if abspath(PROGRAM_FILE) == @__FILE__
    papers = isempty(ARGS) ? PAPERS : ARGS[1]
    println("Selection (", SELECTION, "):")
    for l in docx_lines(joinpath(papers, SELECTION))
        occursin(r"most complete datasets|No paper covers", l) && println("   ", l)
    end
    for l in literature(papers)
        println("\n", l.run, " <- ", l.source, ", ", l.table, ": ", length(l.T_K), " points, ",
                minimum(l.T_K), "-", maximum(l.T_K), " K", isempty(l.not_given) ? "" : "; no value at $(l.not_given) K")
        println("     T_K  = ", l.T_K)
        println("     visc = ", l.visc)
    end
end
