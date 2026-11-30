# Extracts the data of Bergua et al. (2022) for L-menthol + decanoic acid, [Men:Dec], at LM:CA 1:1 and 1:2 from SI
# Table S10, and derives the isothermal compressibility:
#   alpha   = -(1/rho) drho/dT, from a quadratic fit of rho(T) of each composition (centred at 310 K)
#   kappa_S = 1/(rho u²)
#   kappa_T = kappa_S + T V_m alpha²/C_p,m, with V_m = M/rho and M the molar mass of the mixture
# The expanded uncertainty of kappa_T (k = 2) is propagated from those of rho, u and C_p,m stated in the SI and from the
# fit of alpha (standard uncertainties: half the expanded ones; contributions added in quadrature).
# The 2:1 block of the table is not read: it lies outside the compositions of our viscosity. Copied from
# param_degen_SAFTVRMie_binary/tools; here the heat capacity serves the calorimetric check of the residual heat capacity.
#
# Checks: the uncertainties stated below the table, the number of rows and their temperatures, and four values per
# composition, typed from the SI.
#
# Run from this folder (Julia standard library only):
#   julia tools/extract_bergua.jl [folder of the SI file = ../literature/papers_LMCA] [output file = CSV/bergua2022_LM_CA.csv]
# Writes CSV/bergua2022_LM_CA.csv.
using Printf
include(joinpath(@__DIR__, "dump_docx.jl"))                       # docx_lines

papers = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "..", "..", "literature", "papers_LMCA")
si     = joinpath(papers, "SI-2022-Bergua-L-menthol-based-eutectic-solvents-Characterization-and.docx")
out    = length(ARGS) >= 2 ? ARGS[2] : joinpath(@__DIR__, "..", "CSV", "bergua2022_LM_CA.csv")

# composition, mole fraction of LM, molar mass [g/mol] (156.27 and 172.27 g/mol, those of the candidates), expected rows
blocks = [(label = "1:1", x = 1 / 2, M = (156.27 + 172.27) / 2, n = 20, T1 = 290.65),
          (label = "1:2", x = 1 / 3, M = (156.27 + 2 * 172.27) / 3, n = 18, T1 = 295.65)]
# values typed from the SI, checked below: (T, rho, u, Cp,m, eta)
typed = Dict("1:1" => (298.15, 896.06, 1352.34, 343.0, 15.814), "1:2" => (295.65, 897.99, 1357.29, 349.0, 14.108))
U_rho, U_u, Ur_Cp, Ur_eta = 0.05, 0.5, 0.01, 0.01                  # expanded (k = 2), as stated below the table

lines = docx_lines(si)
i_tab = findfirst(l -> startswith(l, "Table S10."), lines)
i_tab === nothing && error("Table S10 not found")
ok = Bool[]
check(name, cond) = (push!(ok, cond); @printf("  %-70s %s\n", name, cond ? "ok" : "FAILED"))

# the uncertainty statement below the table (super- and subscript marks and spaces removed)
i_unc = i_tab + findfirst(l -> startswith(l, "Standard uncertainties are"), lines[i_tab+1:end])
unc = replace(lines[i_unc], r"[\^_ ]" => "")
println("Below Table S10: ", lines[i_unc])
check("stated: U(rho) = 0.05 kg/m3, U(u) = 0.5 m/s, U(Cp,m) = 1 %, U(eta) = 1 %",
      occursin("Ucρ=0.05kg", unc) && occursin("Ucu=0.5m", unc) && occursin("UcCp,m=1%", unc) && occursin("Uc(η)=1%", unc))

num(s) = isempty(s) ? NaN : parse(Float64, s)
function read_block(label)
    s = i_tab + findfirst(l -> occursin("[Men:Dec] ($label)", l), lines[i_tab+1:end])
    rows = NTuple{5,Float64}[]
    for l in lines[s+1:end]
        (occursin("[Men:Dec]", l) || startswith(l, "[END TABLE")) && break
        c = strip.(split(split(l, ": ", limit = 2)[2], " | "))
        length(c) == 8 || error("[Men:Dec] ($label): a row with $(length(c)) cells: $l")
        push!(rows, (num(c[1]), num(c[2]), num(c[3]), num(c[4]), num(c[8])))   # T, rho, u, Cp,m, eta
    end
    return rows
end

io = IOBuffer()
println(io, "# Bergua, F. et al. (2022). L-menthol-based eutectic solvents: Characterization and application in the removal of drugs from water. J. Mol. Liq. 352, 118754. https://doi.org/10.1016/j.molliq.2022.118754")
println(io, "# SI Table S10, [Men:Dec] (menthol + decanoic acid), p = 0.1 MPa; extracted by tools/extract_bergua.jl. LMCA is the molar ratio LM:CA.")
println(io, "# Expanded uncertainties (k = 2) stated in the SI: rho 0.05 kg/m3, u 0.5 m/s, Cp,m 1 %, eta 1 %.")
println(io, "# Derived: alpha = -(1/rho) drho/dT from a quadratic fit of rho(T) at each composition; kappa_S = 1/(rho u^2); kappa_T = kappa_S + T V_m alpha^2/Cp,m, V_m = M/rho.")
println(io, "# U_kappaT: expanded uncertainty (k = 2) of kappa_T, propagated from rho, u, Cp,m and the fit of alpha. eta = NaN: no value in the SI.")
println(io, "LMCA,x_LM,M_g_mol,T_K,rho_kg_m3,u_m_s,Cp_J_mol_K,eta_mPa_s,alpha_1_K,kappaS_1_GPa,kappaT_1_GPa,U_kappaT_1_GPa,U_rho_kg_m3,U_u_m_s,U_Cp_J_mol_K,U_eta_mPa_s")

for b in blocks
    rows = read_block(b.label)
    T, rho, u, Cp, eta = (getindex.(rows, k) for k in 1:5)
    n = length(T)
    println("\n[Men:Dec] ($(b.label)): $n rows, $(T[1])-$(T[end]) K")
    check("$(b.label): $(b.n) rows, $(b.T1)-338.15 K in steps of 2.5 K",
          n == b.n && T[1] == b.T1 && T[end] == 338.15 && all(abs.(diff(T) .- 2.5) .< 1e-9))
    tv = typed[b.label]
    k = findfirst(==(tv[1]), T)
    check("$(b.label): values at $(tv[1]) K as typed", k !== nothing && (rho[k], u[k], Cp[k], eta[k]) == tv[2:5])
    check("$(b.label): rho, u and Cp,m at every temperature", all(isfinite, rho) && all(isfinite, u) && all(isfinite, Cp))
    nmiss = count(isnan, eta)
    nmiss > 0 && println("  no viscosity at: ", join(T[isnan.(eta)], ", "), " K")

    # alpha from a quadratic fit of rho(T), with the covariance of the fit for its uncertainty
    X = hcat(ones(n), T .- 310, (T .- 310) .^ 2)
    c = X \ rho
    res = rho .- X * c
    s_fit = sqrt(sum(abs2, res) / (n - 3))
    s = max(s_fit, U_rho / 2)                                       # standard uncertainty of a density point
    C = s^2 * inv(X' * X)
    alpha = -(c[2] .+ 2c[3] .* (T .- 310)) ./ rho
    u_alpha = [sqrt([0, 1, 2(t - 310)]' * C * [0, 1, 2(t - 310)]) for t in T] ./ rho
    M = b.M * 1e-3
    kS = 1 ./ (rho .* u .^ 2)
    kT = kS .+ T .* (M ./ rho) .* alpha .^ 2 ./ Cp
    # standard uncertainties of the contributions: u, rho, Cp,m (only in the second term), alpha
    uk = sqrt.((2 .* kS ./ u .* (U_u / 2)) .^ 2 .+ (kT ./ rho .* (U_rho / 2)) .^ 2 .+
               ((kT .- kS) .* (Ur_Cp / 2)) .^ 2 .+ (2 .* (kT .- kS) ./ alpha .* u_alpha) .^ 2)
    @printf("  quadratic fit of rho: rms residual %.3f kg/m3; alpha %.4e to %.4e 1/K (u(alpha)/alpha %.2f-%.2f %%)\n",
            sqrt(sum(abs2, res) / n), alpha[1], alpha[end], 100 * minimum(u_alpha ./ alpha), 100 * maximum(u_alpha ./ alpha))
    @printf("  kappa_T %.4f-%.4f 1/GPa; the C_p term is %.1f-%.1f %% of kappa_T; U(kappa_T) (k = 2) %.2f-%.2f %%\n",
            1e9 * kT[1], 1e9 * kT[end], 100 * minimum((kT .- kS) ./ kT), 100 * maximum((kT .- kS) ./ kT),
            100 * minimum(2uk ./ kT), 100 * maximum(2uk ./ kT))
    sl = (X[:, 1:2] \ Cp)[2]
    @printf("  C_p,m %.0f-%.0f J/mol/K, least-squares slope %.2f J/mol/K² (%.2f-%.2f K)\n", Cp[1], Cp[end], sl, T[1], T[end])
    for k in 1:n
        @printf(io, "%s,%.10f,%.4f,%.2f,%.2f,%.2f,%.0f,%s,%.6e,%.6f,%.6f,%.6f,%.2f,%.1f,%.2f,%s\n", b.label, b.x, b.M, T[k],
                rho[k], u[k], Cp[k], isnan(eta[k]) ? "NaN" : @sprintf("%.3f", eta[k]), alpha[k], 1e9 * kS[k], 1e9 * kT[k],
                1e9 * 2uk[k], U_rho, U_u, Ur_Cp * Cp[k], isnan(eta[k]) ? "NaN" : @sprintf("%.4f", Ur_eta * eta[k]))
    end
end

mkpath(dirname(out))
write(out, String(take!(io)))
println("\nwritten: ", normpath(out))
println("All checks passed: ", all(ok))
