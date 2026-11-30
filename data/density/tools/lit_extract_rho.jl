# Extract the literature densities in lit_rho_data.jl from the original papers:
#   Deepika 2022, Table 5 (article PDF, read with pdftotext): Men:DA 0.50:0.50 (LM:CA 1:1) and 0.33:0.67 (1:2), ρ in g·cm⁻³
#   Bergua 2022, SI Table S10 (supporting-information .docx): [Men:Dec] (1:1) and (1:2), ρ in kg·m⁻³
#   Verma 2021, SI Table S1 (supporting-information .docx): DL-menthol + decanoic acid 1:1, ρ in g/cm³
# Also checks that the Dietz 2019 SI has no density data, which is why it is not one of the sources.
# Prints each series, the points the tables leave out, and the vectors typed into lit_rho_data.jl.
#
# Usage:  julia lit_extract_rho.jl [PAPERS folder]
# Needs pdftotext on the PATH (it comes with Git for Windows); also used by verify_aard_rho.jl.

include(joinpath(@__DIR__, "dump_docx.jl"))     # docx_lines

const PAPERS    = "PAPERS"   # the folder of the papers (local copies, not in this repository)
const DEEPIKA   = "LM/2022-Deepika-Water-Miscibility-Surface-Tension-Density-and-Dynamic-Viscosity-of-Hydrophobic-Deep-Eutectic-Solvents-Composed-of-Capric-Acid-Menthol-and-Thymol.pdf"
const BERGUA_SI = "LM/SI-2022-Bergua-L-menthol-based-eutectic-solvents-Characterization-and-application-in-the-removal-of-drugs-from-water.docx"
const VERMA_SI  = "LM/SI-2021-Verma-Separation-of-low-molecular-weight-alcohols-from-water-with-deep-eutectic-solvents-Liquid-liquid-equilibria-and-process-simulations.docx"
const DIETZ_SI  = "LM/SI-2019-Dietz-Determination-of-the-Total-Vapor-Pressure-of-Hydrophobic-Deep-Eutectic-Solvents-Experiments-and-Perturbed-Chain-Statistical-Associating-Fluid-Theory-Modeling.pdf"

pdf_text(pdf) = read(`pdftotext -layout -enc UTF-8 $pdf -`, String)
cells(l) = strip.(split(split(l, ": ", limit=2)[2], " | "))       # "  r3: a | b | c" -> ["a", "b", "c"]

# Deepika 2022, Table 5: one row of the Men:DA block, e.g. "0.50:0.50  0.900  0.896 ..."; "n.d." entries are skipped
function deepika_table5(pdf, ratio)
    lines = split(pdf_text(pdf), '\n')
    i = findfirst(l -> occursin("Table 5. Densities (ρ/g·cm−3)", l), lines)
    h = i + findfirst(l -> occursin("T/K =", l), lines[i+1:end])                       # temperature header
    T = [parse(Float64, m.captures[1]) for m in eachmatch(r"T/K = ([\d.]+)", lines[h])]
    s = h + findfirst(l -> strip(l) == "Men:DA", lines[h+1:end])                      # Men:DA block ...
    e = s + findfirst(l -> occursin(r"^\s*[A-Za-z]+:[A-Za-z]+\s*$", l), lines[s+1:end]) # ... up to Thy:DA
    row = only(l for l in lines[s+1:e-1] if startswith(strip(l), ratio))
    tok = split(strip(row))[2:end]
    length(tok) == length(T) || error("Deepika Table 5, $ratio: $(length(tok)) entries for $(length(T)) temperatures")
    v = tryparse.(Float64, tok); keep = v .!== nothing
    return (T_K = T[keep], rho = Float64.(v[keep]), unit = "g/cm3", not_given = T[.!keep])
end

# Bergua 2022, SI Table S10: block "[Men:Dec] (1:1)" etc.; T in the first column, ρ in the column headed "ρ /kg·m^-3"
function bergua_tableS10(docx, ratio)
    lines = docx_lines(docx)
    i  = findfirst(l -> startswith(l, "Table S10."), lines)
    t0 = i + findfirst(l -> startswith(l, "[TABLE"), lines[i+1:end])
    hdr = cells(lines[t0+1])
    j  = only(j for (j, h) in enumerate(hdr) if startswith(h, "ρ"))
    occursin("kg·m^-3", hdr[j]) || error("Bergua Table S10: unexpected density unit '$(hdr[j])'")
    s  = t0 + findfirst(l -> occursin("[Men:Dec] ($ratio)", l), lines[t0+1:end])
    T = Float64[]; rho = Float64[]; not_given = Float64[]
    for l in lines[s+1:end]
        (occursin("[Men:Dec]", l) || startswith(l, "[END TABLE")) && break
        c = cells(l); t = parse(Float64, c[1])
        v = length(c) >= j ? tryparse(Float64, c[j]) : nothing
        v === nothing ? push!(not_given, t) : (push!(T, t); push!(rho, v))
    end
    return (T_K = T, rho = rho, unit = "kg/m3", not_given = not_given)
end

# Verma 2021, SI Table S1: "Temperature (K) | Density(g/cm^3) | Viscosity(Pa.s)", one DES (DL-menthol:decanoic acid 1:1)
function verma_tableS1(docx)
    lines = docx_lines(docx)
    i  = findfirst(l -> startswith(l, "Table S1. Density"), lines)
    t0 = i + findfirst(l -> startswith(l, "[TABLE"), lines[i+1:end])
    hdr = cells(lines[t0+1])
    occursin("(K)", hdr[1]) || error("Verma Table S1: unexpected temperature header '$(hdr[1])'")
    j = only(j for (j, h) in enumerate(hdr) if startswith(h, "Density"))
    occursin("g/cm^3", hdr[j]) || error("Verma Table S1: unexpected density unit '$(hdr[j])'")
    T = Float64[]; rho = Float64[]; not_given = Float64[]
    for l in lines[t0+2:end]
        startswith(l, "[END TABLE") && break
        c = cells(l); t = parse(Float64, c[1]); v = tryparse(Float64, c[j])
        v === nothing ? push!(not_given, t) : (push!(T, t); push!(rho, v))
    end
    return (T_K = T, rho = rho, unit = "g/cm3", not_given = not_given)
end

# Dietz 2019 SI: table titles, and whether the word "density" appears anywhere in it
function dietz_si_check(pdf)
    txt = pdf_text(pdf)
    titles = unique(strip(m.match) for m in eachmatch(r"Table S\.\d+\s+[^\n]{0,90}", txt))
    return (titles = titles, mentions_density = occursin(r"densit"i, txt))
end

# All series used in the comparison, keyed like the entries of lit_rho_data.jl
function literature(papers = PAPERS)
    dk, bg, vm = joinpath(papers, DEEPIKA), joinpath(papers, BERGUA_SI), joinpath(papers, VERMA_SI)
    return [
        merge((run = "LM1_CA1-1bar", source = "Deepika 2022", table = "Table 5, Men:DA 0.50:0.50"),     deepika_table5(dk, "0.50:0.50")),
        merge((run = "LM1_CA1-1bar", source = "Bergua 2022",  table = "SI Table S10, [Men:Dec] (1:1)"), bergua_tableS10(bg, "1:1")),
        merge((run = "LM1_CA1-1bar", source = "Verma 2021",   table = "SI Table S1, DL-menthol:decanoic acid 1:1"), verma_tableS1(vm)),
        merge((run = "LM1_CA2-1bar", source = "Deepika 2022", table = "Table 5, Men:DA 0.33:0.67"),     deepika_table5(dk, "0.33:0.67")),
        merge((run = "LM1_CA2-1bar", source = "Bergua 2022",  table = "SI Table S10, [Men:Dec] (1:2)"), bergua_tableS10(bg, "1:2")),
    ]
end

if abspath(PROGRAM_FILE) == @__FILE__
    papers = isempty(ARGS) ? PAPERS : ARGS[1]
    d = dietz_si_check(joinpath(papers, DIETZ_SI))
    println("Dietz 2019 SI: ", d.mentions_density ? "mentions density - check it" : "no mention of density anywhere")
    foreach(t -> println("   ", t), d.titles)
    for l in literature(papers)
        println("\n", l.run, " <- ", l.source, ", ", l.table, ": ", length(l.T_K), " points, ",
                minimum(l.T_K), "-", maximum(l.T_K), " K, ρ in ", l.unit,
                isempty(l.not_given) ? "" : "; no value at $(l.not_given) K")
        println("     T_K = ", l.T_K)
        println("     rho = ", l.rho)
    end
end
