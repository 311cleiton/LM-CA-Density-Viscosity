# Ideal-gas heat capacity of L-menthol and decanoic acid by the Joback group contribution (bin_common.jl,
# joback_ideal), at the temperatures of Bergua et al. (2022) for LM:CA 1:1 and 1:2, with the mole average of each
# mixture. In the binary model each species carries its own C_p^ig; C_p,m of a model is then C_p^ig + C_p,res.
# Run from this folder:
#   julia --project=julia_env tools/joback_cpig.jl
# Writes CSV/joback_cpig.csv.
include(joinpath(@__DIR__, "..", "bin_common.jl"))

ig  = joback_ideal()
B   = read_table(joinpath(@__DIR__, "..", "CSV", "bergua2022_LM_CA.csv"))
lab = column(B, "LMCA"; T = String)
T   = column(B, "T_K")
x   = column(B, "x_LM")
out = joinpath(@__DIR__, "..", "CSV", "joback_cpig.csv")
p   = 0.1e6

rows = ["# Joback ideal-gas heat capacity (Clapeyron JobackIdeal; groups of reports/_source/saft_bergua_check.jl), at the temperatures of Bergua et al. (2022)",
        "LMCA,x_LM,T_K,Cpig_LM_J_mol_K,Cpig_CA_J_mol_K,Cpig_mix_J_mol_K"]
for k in eachindex(T)
    cLM = isobaric_heat_capacity(ig, p, T[k], [1.0, 0.0])
    cCA = isobaric_heat_capacity(ig, p, T[k], [0.0, 1.0])
    push!(rows, @sprintf("%s,%.10f,%.2f,%.3f,%.3f,%.3f", lab[k], x[k], T[k], cLM, cCA, x[k] * cLM + (1 - x[k]) * cCA))
end
write(out, join(rows, "\n") * "\n")
for l in ("1:1", "1:2"), t in (298.15, 318.15, 338.15)
    k = findfirst(i -> lab[i] == l && T[i] == t, eachindex(T))
    c = split(rows[k+2], ",")
    @printf("%s at %.2f K: C_p^ig LM %s, CA %s, mixture %s J/mol/K\n", l, t, c[4], c[5], c[6])
end
println("written: ", normpath(out))
