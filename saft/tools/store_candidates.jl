# Stores the candidates of choose_bin.jl in the Clapeyron database (decision 6 of
# reports/2026-11-17-TODO-refit-LM-CA-1-1-and-1-2.md). Each candidate becomes two species, LM_bin2_<name> and
# CA_bin2_<name> (the suffix bin2: fitted to our densities of LM:CA 1:1 and 1:2):
#   - SAFTVRMie_like.csv: Mw, m, sigma, epsilon, lambda_r, lambda_a = 6 and one H and one e site per species;
#   - SAFTVRMie_assoc.csv: the self-association of each species, and the LM-CA cross-association for the pairs
#     H(LM)-e(CA) and e(LM)-H(CA), computed with the :dufal rule of the fits:
#     epsilon_HB,12 = (epsilon_HB,1 + epsilon_HB,2)/2 and K_12 = ((K_1^(1/3) + K_2^(1/3))/2)^3.
# With the cross-association stored explicitly, the models load without assoc_options:
#     SAFTVRMie(["LM_bin2_E", "CA_bin2_E"])
# The other cross terms follow Clapeyron's default rules for SAFT-VR Mie, as in the fits (no unlike rows, k12 = 0).
#
# Stored: the candidates in CANDIDATES (below), those with kappa_T within 1 % at every point.
# The parameters are copied as text from CSV/candidates.csv (10 significant digits); K is written in m³ with 11.
# The rows go into the block of DES rows right below the header line, between blank lines, with DIPPR Number 0 and
# source param_degen_SAFTVRMie_binary_v2/choose_bin (the script that chose the candidates). Rows of the same species are replaced, so the script can
# run again. Each file keeps its line endings.
#
# Run from this folder (Julia standard library only):
#   julia tools/store_candidates.jl
# tools/verify_bin.jl checks the rows and the properties of the models loaded from them.
using Printf

const CANDIDATES = ["B", "D", "E", "A2"]            # kappa_T within 1 % at every point
const SOURCE     = "param_degen_SAFTVRMie_binary_v2/choose_bin"
# the names of the two species of candidate `name` in the database
species_names(name) = ("LM_bin2_$name", "CA_bin2_$name")
const MW_TEXT    = ("156.27", "172.27")                     # as MW in bin_common.jl
const DB_DIR     = joinpath(homedir(), ".julia", "dev", "Clapeyron", "database", "SAFT", "SAFTVRMie")
const CAND_FILE  = joinpath(@__DIR__, "..", "CSV", "candidates.csv")

# the rows of CSV/candidates.csv as text, by name ("bin_B", ...)
function candidate_table(file = CAND_FILE)
    lines = filter(l -> !isempty(strip(l)) && !startswith(l, "#"), readlines(file))
    hdr = String.(split(lines[1], ","))
    rows = [String.(split(l, ",")) for l in lines[2:end]]
    return Dict(r[1] => Dict(zip(hdr, r)) for r in rows)
end

bondvol_m3(lnK_text) = exp(parse(Float64, lnK_text)) * 1e-30   # K [Å³] = exp(ln K) as in setparams! of bin_common.jl
e11(x) = @sprintf("%.10e", x)

# the like and assoc rows of the candidate `name` (c: its row of candidates.csv)
function candidate_rows(name, c)
    lm, ca = species_names(name)
    like = [join([sp, "0", mw, c["m_$s"], c["sigma_$s"], c["epsilon_$s"], c["lambda_r_$s"], "6.0", "1", "1", SOURCE], ",")
            for (sp, s, mw) in ((lm, "LM", MW_TEXT[1]), (ca, "CA", MW_TEXT[2]))]
    e1, e2 = parse(Float64, c["epsilon_HB_LM"]), parse(Float64, c["epsilon_HB_CA"])
    K1, K2 = bondvol_m3(c["lnK_LM"]), bondvol_m3(c["lnK_CA"])
    e12 = @sprintf("%.10g", (e1 + e2) / 2)
    K12 = e11(((cbrt(K1) + cbrt(K2)) / 2)^3)
    assoc = [join([lm, "", "H", lm, "", "e", c["epsilon_HB_LM"], e11(K1), SOURCE], ","),
             join([ca, "", "H", ca, "", "e", c["epsilon_HB_CA"], e11(K2), SOURCE], ","),
             join([lm, "", "H", ca, "", "e", e12, K12, SOURCE], ","),
             join([lm, "", "e", ca, "", "H", e12, K12, SOURCE], ",")]
    return like, assoc
end

function all_rows(C = candidate_table())
    like, assoc = String[], String[]
    for name in CANDIDATES
        haskey(C, "bin_$name") || error("candidates.csv has no candidate bin_$name")
        l, a = candidate_rows(name, C["bin_$name"])
        append!(like, l)
        append!(assoc, a)
    end
    return like, assoc
end

# writes `rows` at the end of the block of DES rows below the header line (or opens the block), after removing every
# row whose first field (species, or species1) is a species of `rows`
function insert_rows(file, rows)
    txt = read(file, String)
    eol = occursin("\r\n", txt) ? "\r\n" : "\n"
    lines = String.(split(txt, eol))
    trail = isempty(lines[end])
    trail && pop!(lines)
    ours = Set(lowercase(first(split(r, ","))) for r in rows)
    n0 = length(lines)
    filter!(l -> !(lowercase(first(split(l, ","))) in ours), lines)
    removed = n0 - length(lines)
    h = findfirst(l -> startswith(l, "species"), lines)
    h === nothing && error("$file: no header line")
    if h < length(lines) && isempty(lines[h+1])
        e = findnext(isempty, lines, h + 2)
        e === nothing && error("$file: the block of DES rows is not closed by a blank line")
        splice!(lines, e:e-1, rows)
    else
        splice!(lines, h+1:h, vcat([""], rows, [""]))
    end
    write(file, join(lines, eol) * (trail ? eol : ""))
    return removed
end

function main()
    like, assoc = all_rows()
    for (f, rows) in (("SAFTVRMie_like.csv", like), ("SAFTVRMie_assoc.csv", assoc))
        file = joinpath(DB_DIR, f)
        removed = insert_rows(file, rows)
        @printf("%s: %d rows written (%d old rows of these species removed)\n", file, length(rows), removed)
        foreach(r -> println("  ", r), rows)
    end
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
