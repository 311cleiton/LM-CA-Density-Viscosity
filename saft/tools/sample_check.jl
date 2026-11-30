# Do the samples of Bergua et al. (2022) match ours? LM:CA 1:1 and 1:2, at the temperatures both list (within 0.005 K):
#   density:   RD = 100(rho_Bergua/rho_ours - 1), ours from data/density/raw-rho-data.csv
#   viscosity: RD = 100(eta_ours/eta_Bergua - 1), ours from CSV/raw-visc-data.csv (tools/extract_visc.jl); the
#              literature value is the reference, as in data/viscosity
# How much the difference between the samples could change kappa_T and C_p,m of Bergua et al.: the mean relative
# density offset delta is read as an equivalent temperature offset, dT = -delta/alpha (the temperature shift that turns
# our density into theirs), carried to kappa_T and C_p,m by their own temperature slopes:
#   d(kappa_T)/kappa_T = (dln kappa_T/dT) dT,   d(C_p,m)/C_p,m = (dln C_p,m/dT) dT.
# This reading is taken as the upper estimate. Two checks of it:
#   - the viscosity: a sample that behaves as ours at T + dT would have a viscosity lower by -(dln eta/dT) dT; the
#     predicted RD of the viscosity is compared with the measured one;
#   - the composition: the change dx_LM = delta rho/(drho/dx_LM) that would explain delta, with drho/dx_LM from the
#     1:1 and 1:2 densities of Bergua et al.
# The lower estimate reads delta as an offset of the density measurement alone: kappa_T = 1/(rho u²) + T M alpha²/
# (rho C_p,m) then changes by -delta.
#
# Run from this folder (Julia standard library only):
#   julia tools/sample_check.jl
# Writes CSV/sample_check.csv (point by point) and CSV/sample_difference.csv (per composition).
using Printf
include(joinpath(@__DIR__, "read_rho_data.jl"))                  # read_rho

bergua_file = joinpath(@__DIR__, "..", "CSV", "bergua2022_LM_CA.csv")
visc_file   = joinpath(@__DIR__, "..", "CSV", "raw-visc-data.csv")
rho_file    = joinpath(@__DIR__, "..", "..", "data", "density", "raw-rho-data.csv")
out_points  = joinpath(@__DIR__, "..", "CSV", "sample_check.csv")
out_summary = joinpath(@__DIR__, "..", "CSV", "sample_difference.csv")
comps = [("1:1", "LM1_CA1-1bar"), ("1:2", "LM1_CA2-1bar")]
mean(x) = sum(x) / length(x)

# CSV with "#" comments and a header -> Dict column => vector of strings
function read_csv(file)
    L = filter(l -> !isempty(strip(l)) && !startswith(l, "#"), readlines(file))
    hdr = split(L[1], ",")
    rows = [split(l, ",") for l in L[2:end]]
    return Dict(String(h) => [String(r[k]) for r in rows] for (k, h) in enumerate(hdr))
end
# block layout (header, then "name," and "T,value" rows) -> Dict name => (T [°C], value)
function read_blocks(file)
    out = Dict{String,Tuple{Vector{Float64},Vector{Float64}}}()
    name = ""
    for l in readlines(file)[2:end]
        c = split(strip(l), ",")
        (length(c) < 2 || (isempty(c[1]) && isempty(c[2]))) && continue
        if isempty(c[2])
            name = String(c[1]); out[name] = (Float64[], Float64[])
        else
            push!(out[name][1], parse(Float64, c[1])); push!(out[name][2], parse(Float64, c[2]))
        end
    end
    return out
end
# least-squares slope of y against x
slope(x, y) = (xm = mean(x); ym = mean(y); sum((x .- xm) .* (y .- ym)) / sum((x .- xm) .^ 2))

B = read_csv(bergua_file)
bcol(name, lab) = parse.(Float64, B[name][B["LMCA"] .== lab])
visc = read_blocks(visc_file)
rhos = Dict(r.name => r for r in read_rho(rho_file))

pts = ["LMCA,T_K,rho_ours_kg_m3,rho_Bergua_kg_m3,RD_rho_pct,eta_ours_mPa_s,eta_Bergua_mPa_s,RD_eta_pct"]
summ = ["LMCA,n_rho,meanRD_rho_pct,AARD_rho_pct,n_eta,meanRD_eta_pct,AARD_eta_pct,alpha_1_K,dT_equiv_K,dlnkappaT_dT_1_K,dkappaT_rel_pct,dlnCp_dT_1_K,dCp_rel_pct,RD_eta_pred_if_dT_pct,dkappaT_rel_density_only_pct,drho_dxLM_kg_m3,dxLM_needed"]
res = Dict{String,Any}()
for (lab, run) in comps
    T, rho, eta = bcol("T_K", lab), bcol("rho_kg_m3", lab), bcol("eta_mPa_s", lab)
    alpha, kT, Cp = bcol("alpha_1_K", lab), bcol("kappaT_1_GPa", lab), bcol("Cp_J_mol_K", lab)
    r = rhos[run]
    Tv, ev = visc[run]
    rd_rho, rd_eta = Float64[], Float64[]
    println("\nLM:CA $lab: Bergua et al. against our $run")
    for (k, t) in enumerate(T)
        i = findfirst(x -> abs(x + 273.15 - t) < 0.005, r.T)
        j = findfirst(x -> abs(x + 273.15 - t) < 0.005, Tv)
        (i === nothing && j === nothing) && continue
        ro = i === nothing ? NaN : r.rho[i]
        eo = (j === nothing || isnan(eta[k])) ? NaN : ev[j]
        a = 100 * (rho[k] / ro - 1); b = 100 * (eo / eta[k] - 1)
        isnan(a) || push!(rd_rho, a); isnan(b) || push!(rd_eta, b)
        @printf("  %.2f K: density ours %s, Bergua %.2f kg/m³ (%s); viscosity ours %s, Bergua %.3f mPa·s (%s)\n", t,
                isnan(ro) ? "-" : @sprintf("%.2f", ro), rho[k], isnan(a) ? "-" : @sprintf("%+.3f %%", a),
                isnan(eo) ? "-" : @sprintf("%.4f", eo), eta[k], isnan(b) ? "-" : @sprintf("%+.2f %%", b))
        push!(pts, @sprintf("%s,%.2f,%s,%.2f,%s,%s,%s,%s", lab, t, isnan(ro) ? "NaN" : @sprintf("%.2f", ro), rho[k],
                            isnan(a) ? "NaN" : @sprintf("%.4f", a), isnan(eo) ? "NaN" : @sprintf("%.4f", eo),
                            isnan(eta[k]) ? "NaN" : @sprintf("%.3f", eta[k]), isnan(b) ? "NaN" : @sprintf("%.3f", b)))
    end
    δ = mean(rd_rho) / 100
    am = mean(alpha)
    dT = -δ / am
    sk, sc = slope(T, log.(kT)), slope(T, log.(Cp))
    res[lab] = (T = T, rho = rho)
    @printf("  density: %d temperatures, mean RD %+.3f %% (%+.3f to %+.3f %%), AARD %.3f %%\n", length(rd_rho), 100δ,
            minimum(rd_rho), maximum(rd_rho), mean(abs.(rd_rho)))
    @printf("  viscosity: %d temperatures, mean RD %+.2f %% (%+.2f to %+.2f %%), AARD %.2f %%\n", length(rd_eta), mean(rd_eta),
            minimum(rd_eta), maximum(rd_eta), mean(abs.(rd_eta)))
    @printf("  equivalent temperature offset dT = %+.2f K (alpha %.3e 1/K): kappa_T %+.2f %%, C_p,m %+.2f %%\n", dT, am,
            100 * sk * dT, 100 * sc * dT)
    ok_eta = .!isnan.(eta)
    se = slope(T[ok_eta], log.(eta[ok_eta]))
    @printf("  check: such a sample would have RD of the viscosity %+.2f %% (dln eta/dT = %.4f 1/K); measured %+.2f %%\n",
            -100 * se * dT, se, mean(rd_eta))
    @printf("  lower estimate (offset of the density measurement alone): kappa_T %+.2f %%\n", -100δ)
    push!(summ, @sprintf("%s,%d,%.4f,%.4f,%d,%.3f,%.3f,%.4e,%.3f,%.5e,%.3f,%.5e,%.3f,%.2f,%.3f", lab, length(rd_rho), 100δ,
                         mean(abs.(rd_rho)), length(rd_eta), mean(rd_eta), mean(abs.(rd_eta)), am, dT, sk, 100 * sk * dT,
                         sc, 100 * sc * dT, -100 * se * dT, -100δ))
end

# drho/dx_LM from Bergua's 1:1 and 1:2 at their shared temperatures, and the composition change that would explain
# each density offset
a, b = res["1:1"], res["1:2"]
d = [(a.rho[i] - b.rho[findfirst(==(t), b.T)]) / (1 / 2 - 1 / 3) for (i, t) in enumerate(a.T) if t in b.T]
dr = mean(d)
@printf("\ndrho/dx_LM from Bergua's 1:1 and 1:2 (%d temperatures): %.2f kg/m³ per unit mole fraction (%.2f to %.2f)\n",
        length(d), dr, extrema(d)...)
for (k, (lab, _)) in enumerate(comps)
    c = split(summ[k+1], ",")
    δ = parse(Float64, c[3]) / 100
    dx = δ * mean(res[lab].rho) / dr
    @printf("  %s: a composition change of %+.3f in x_LM would explain the density offset\n", lab, dx)
    summ[k+1] *= @sprintf(",%.3f,%.4f", dr, dx)
end

mkpath(dirname(out_points))
write(out_points, join(pts, "\n") * "\n")
write(out_summary, join(summ, "\n") * "\n")
println("\nwritten: ", normpath(out_points), "\n         ", normpath(out_summary))
