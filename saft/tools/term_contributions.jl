# Contributions of the four terms of SAFT-VR Mie (hard sphere, dispersion, chain, association) to the residual Helmholtz
# energy of the liquid and to the derivatives that the data of this folder measure:
#   - Z (the pressure: our density), the stiffness 1/(rho R T kappa_T) (the speed of sound), the thermal pressure
#     (dp/dT)_v (the thermal expansion, alpha = kappa_T (dp/dT)_v), U and C_V (the heat capacity), and the residual
#     chemical potentials (the vapor pressure, through the fugacity of each species in the liquid,
#     f_i = x_i R T/v exp(mu_i^res/RT), which equals its partial pressure above the liquid for an ideal vapor).
# Sets: the candidates B, D, E, A2, A and C2, from
# CSV/candidates.csv, in LM:CA 1:1 at 0.1 MPa and 293-373 K; and, at 298.15 K only, the eligible points of the scan
# within S_ref (CSV/scan_eval.csv) and the promising sets (CSV/promising.csv).
#
# Definitions, with a_t = A_t/(nRT) of term t at the molar volume v, the temperature T and the mole fractions x:
#   Z_t = -v da_t/dv                         (Z - 1 = sum_t Z_t)
#   K_t = v^2 d2a_t/dv2                      (1/(rho R T kappa_T) = 1 + sum_t K_t, rho = 1/v)
#   G_t = Z_t + T dZ_t/dT                    ((dp/dT)_v = (R/v)(1 + sum_t G_t))
#   U_t/RT = -T da_t/dT;  C_V,t/R = -2T da_t/dT - T^2 d2a_t/dT2
#   mu_t,i/RT = d(n a_t)/dn_i at constant T and total volume
# The volume and temperature derivatives come from ForwardDiff (the derivatives of the nonbonded fractions from the
# implicit function theorem, implicit_ad), the composition derivatives from five-point central differences. Each sum
# over the terms is checked against the full model: a_res, kappa_T, alpha and C_V,res (ForwardDiff of the full model)
# and mu_res (five-point differences of the full a_res, as for the terms; see dmu).
#
# Further outputs: the slope of C_p,res at the temperatures of Bergua et al. (1:1, 293-333 K, as in task 2) split into
# the terms of C_V,res and C_p - C_V; the enthalpy of vaporization of each species from the slope of ln f_i against 1/T
# at the four temperatures of Dietz et al., split into the terms; C_V of the association term against T, at the molar
# volume of the liquid at 298.15 K (isochoric, 150-900 K) and along the 0.1 MPa isobar (240-460 K).
#
# Run from this folder:
#   julia -t 8 --project=julia_env tools/term_contributions.jl > logs/term_contributions.log
# Writes CSV/terms_candidates.csv, CSV/terms_state.csv, CSV/terms_cp_slope.csv, CSV/terms_dH.csv,
# CSV/terms_cv_assoc.csv and CSV/terms_scan.csv.
include(joinpath(@__DIR__, "..", "bin_common.jl"))
include(joinpath(@__DIR__, "..", "bin_eval.jl"))             # load_bergua, load_dietz, slope

const HERE   = normpath(joinpath(@__DIR__, ".."))
const TERMS  = ("hs", "disp", "chain", "assoc")
const X11    = [0.5, 0.5]
const P0     = 1e5
const RG     = CL.Rgas()
const T_REF  = 298.15
const T_DIETZ = [313.0, 333.0, 353.0, 373.0]             # temperatures of Dietz et al. (2019)
const T_GRID = sort(unique(vcat(collect(293.15:5.0:373.15), T_DIETZ)))
const SETS   = ["B", "D", "E", "A2", "A", "C2"]
println("================ TERM CONTRIBUTIONS: saft (p03-viscosity) ================")
println("Clapeyron ", pkgversion(Clapeyron), " from ", pkgdir(Clapeyron), "; threads: ", Threads.nthreads())
ok_all = true
check(ok) = (global ok_all &= ok; ok)

# ------------------------------------------------------------------ terms
# molar a_t = A_t/(nRT) at the molar volume v [m³/mol]; x sums to 1
function aterm(m, t, v, T, x)
    t == "hs" && return CL.a_hs(m, v, T, x)
    t == "disp" && return CL.a_disp(m, v, T, x)
    t == "chain" && return CL.a_chain(m, v, T, x)
    return CL.a_assoc(m, v, T, x)
end
# A_t/(RT) of the amounts n in the total volume V, from the molar a_t at the normalized composition
Aterm(m, t, V, T, n) = (N = sum(n); N * aterm(m, t, V / N, T, n ./ N))

# composition derivatives of F(n) = A/(RT) of the amounts n (total 1): five-point central differences with the step h.
# They converge for steps from 1e-3 to 1e-6, also for nearly saturated sets. ForwardDiff (Clapeyron's
# VT_chemical_potential_res) differs from them for nearly saturated association,
# so the chemical potentials and the fugacities here come from the differences, and the
# difference to ForwardDiff is reported, not checked.
function dmu(F, x; h = 1e-4)
    e(i) = h .* ((1:2) .== i)
    return [(F(x .- 2 .* e(i)) - 8 * F(x .- e(i)) + 8 * F(x .+ e(i)) - F(x .+ 2 .* e(i))) / (12h) for i in 1:2]
end
function term_values(m, t, v, T, x)
    f(y) = aterm(m, t, y[1], y[2], x)
    y = [v, T]
    g = ForwardDiff.gradient(f, y)
    H = ForwardDiff.hessian(f, y)
    mu = dmu(n -> Aterm(m, t, v, T, n), x)
    return (a = f(y), Z = -v * g[1], K = v^2 * H[1, 1], G = -v * g[1] - v * T * H[1, 2], U = -T * g[2],
            Cv = -2T * g[2] - T^2 * H[2, 2], muLM = mu[1], muCA = mu[2])
end

# the liquid at p, T, x: molar volume, the terms, the full model and the checks of the sums
function liquid(m, T, x; p = P0)
    v = vliq(m, p, T, x)
    isfinite(v) || error("no liquid root at $T K")
    tv = Dict(t => term_values(m, t, v, T, x) for t in TERMS)
    s(q) = sum(getfield(tv[t], q) for t in TERMS)
    d = CL.data(m, v, T, x)
    Xs = CL.X(m, v, T, x)
    kT = CL.VT_isothermal_compressibility(m, v, T, x)
    alpha = CL.VT_isobaric_expansivity(m, v, T, x)
    cv = CL.VT_isochoric_heat_capacity(m, v, T, x) - CL.VT_isochoric_heat_capacity(m.idealmodel, v, T, x)
    cp = CL.VT_isobaric_heat_capacity(m, v, T, x) - CL.VT_isobaric_heat_capacity(m.idealmodel, v, T, x)
    mures = dmu(n -> (N = sum(n); N * CL.a_res(m, v / N, T, n ./ N)), x)       # of the full model
    mu_ad = CL.VT_chemical_potential_res(m, v, T, x) ./ (RG * T)
    gV = RG / v * (1 + s(:G))
    st = (v = v, rho = CL.VT_mass_density(m, v, T, x), Z = p * v / (RG * T), eta = CL.packing_fraction(m, d),
          mbar = d[7] / sum(x), XLM = sum(Xs[1]) / 2, XCA = sum(Xs[2]) / 2,
          bonds = 0.5 * sum(x[i] * sum(1 .- Xs[i]) for i in 1:2), monLM = prod(Xs[1]), monCA = prod(Xs[2]),
          kT = kT, alpha = alpha, gV = gV, piT = T * gV - p, cv = cv, cp = cp, fLM = x[1] * RG * T / v * exp(mures[1]),
          fCA = x[2] * RG * T / v * exp(mures[2]), mures = mures, ad_fd = maximum(abs.(mu_ad .- mures)))
    err = (a = abs(s(:a) - CL.a_res(m, v, T, x)), kT = abs(v / (RG * T * (1 + s(:K))) / kT - 1),
           alpha = abs(v / (RG * T * (1 + s(:K))) * gV / alpha - 1), cv = abs(RG * s(:Cv) / cv - 1),
           mu = maximum(abs.([s(:muLM), s(:muCA)] .- mures)))
    return tv, st, err
end
const ERR_TOL = (a = 1e-10, kT = 1e-8, alpha = 1e-8, cv = 1e-8, mu = 1e-8)
passes(err) = all(getfield(err, k) <= getfield(ERR_TOL, k) for k in keys(ERR_TOL))

# ------------------------------------------------------------------ sets
tmpl = make_template()
ctab = read_table(joinpath(HERE, "CSV", "candidates.csv"))
cname = column(ctab, "name"; T = String)
zof(i) = [column(ctab, k)[i] for k in ZNAMES]
ZC = Dict(n => zof(findfirst(==("bin_" * n), cname)) for n in SETS)
B = load_bergua()
B11 = only(filter(b -> b.label == "1:1", B))
jb = joback_ideal()

# ------------------------------------------------------------------ 1. candidates at 293-373 K
println("\n1. candidates, LM:CA 1:1 at 0.1 MPa, ", length(T_GRID), " temperatures from ",
        first(T_GRID), " to ", last(T_GRID), " K; largest error of the sums over the terms (a_res absolute, kappa_T,")
println("   alpha and C_V,res relative, mu_res/RT absolute), and the largest difference of ForwardDiff to the differences in")
println("   mu_res/RT (reported only):")
res = Dict{Tuple{String,Float64},Any}()
for n in SETS
    m = model_at(tmpl, ZC[n])
    worst = (a = 0.0, kT = 0.0, alpha = 0.0, cv = 0.0, mu = 0.0)
    adfd = 0.0
    for T in T_GRID
        tv, st, err = liquid(m, T, X11)
        res[(n, T)] = (tv, st)
        worst = map(max, worst, err)
        adfd = max(adfd, st.ad_fd)
    end
    @printf("   %-3s a %.1e  kT %.1e  alpha %.1e  Cv %.1e  mu %.1e  %s   (ForwardDiff - differences: %.1e)\n", n, worst.a,
            worst.kT, worst.alpha, worst.cv, worst.mu, check(passes(worst)) ? "ok" : "PROBLEM", adfd)
end

out = joinpath(HERE, "CSV", "terms_candidates.csv")
open(out, "w") do io
    println(io, "# contributions of the terms of SAFT-VR Mie, LM:CA 1:1 at 0.1 MPa (tools/term_contributions.jl): a = A/(nRT), ",
            "Z = -v da/dv, K = v^2 d2a/dv2 (1/(rho R T kappa_T) = 1 + sum K), G = Z + T dZ/dT ((dp/dT)_v = (R/v)(1 + sum G)), ",
            "U/RT, C_V/R, mu_i/RT; the row sum is the residual total")
    println(io, "set,T_K,term,a,Z,K,G,U_RT,Cv_R,mu_LM_RT,mu_CA_RT")
    for n in SETS, T in T_GRID
        tv, _ = res[(n, T)]
        for t in (TERMS..., "sum")
            vals = t == "sum" ? [sum(getfield(tv[s], k) for s in TERMS) for k in (:a, :Z, :K, :G, :U, :Cv, :muLM, :muCA)] :
                   [getfield(tv[t], k) for k in (:a, :Z, :K, :G, :U, :Cv, :muLM, :muCA)]
            @printf(io, "%s,%.2f,%s,%s\n", n, T, t, join([@sprintf("%.8g", v) for v in vals], ","))
        end
    end
end
println("   written: ", normpath(out))

out = joinpath(HERE, "CSV", "terms_state.csv")
open(out, "w") do io
    println(io, "# the liquid of LM:CA 1:1 at 0.1 MPa (tools/term_contributions.jl): eta packing fraction, mbar mean segment number, ",
            "X nonbonded fractions, bonds per molecule, monomer fractions X_H X_e, gammaV = (dp/dT)_v, piT = T gammaV - p, ",
            "residual C_V and C_p, f_i = x_i R T/v exp(mu_i^res/RT) (fugacity in the liquid)")
    println(io, "set,T_K,v_cm3_mol,rho_kg_m3,Z,eta,mbar,X_LM,X_CA,bonds_per_molecule,monomer_LM,monomer_CA,kappaT_1_GPa,alpha_1_K,",
            "gammaV_MPa_K,piT_MPa,cvres_J_mol_K,cpres_J_mol_K,fLM_Pa,fCA_Pa,mures_LM_RT,mures_CA_RT")
    for n in SETS, T in T_GRID
        _, s = res[(n, T)]
        @printf(io, "%s,%.2f,%.8g,%.8g,%.6g,%.8g,%.8g,%.8g,%.8g,%.8g,%.6e,%.6e,%.8g,%.8e,%.8g,%.8g,%.8g,%.8g,%.6e,%.6e,%.8g,%.8g\n",
                n, T, s.v * 1e6, s.rho, s.Z, s.eta, s.mbar, s.XLM, s.XCA, s.bonds, s.monLM, s.monCA, s.kT * 1e9, s.alpha,
                s.gV / 1e6, s.piT / 1e6, s.cv, s.cp, s.fLM, s.fCA, s.mures[1], s.mures[2])
    end
end
println("   written: ", normpath(out))

# summary at 298.15 K
println("\n   at 298.15 K: share of the association term in a_res, Z - 1, the stiffness sum K, U_res and C_V,res (%):")
for n in SETS
    tv, s = res[(n, T_REF)]
    sh(q) = 100 * getfield(tv["assoc"], q) / sum(getfield(tv[t], q) for t in TERMS)
    @printf("   %-3s a %5.1f  Z %5.1f  K %5.2f  U %5.1f  Cv %5.1f   eta %.4f  mbar %.3f  bonds/molecule %.3f  kT %.4f 1/GPa  gammaV %.4f MPa/K\n",
            n, sh(:a), sh(:Z), sh(:K), sh(:U), sh(:Cv), s.eta, s.mbar, s.bonds, s.kT * 1e9, s.gV / 1e6)
end

# ------------------------------------------------------------------ 2. slope of C_p,res at the temperatures of Bergua et al.
println("\n2. slope of C_p,res at the temperatures of Bergua et al. (1:1, 293-333.2 K) split into C_V,res of each term and ",
        "C_p - C_V - R;\n   check: the sum of the parts equals the slope of C_p,res of the full model (as in task 2):")
tb = filter(t -> 293.0 <= t <= 333.2, B11.T)
cps = Dict{String,Any}()
for n in SETS
    m = model_at(tmpl, ZC[n])
    parts = Dict(t => Float64[] for t in (TERMS..., "cp_cv"))
    cpres = Float64[]
    for T in tb
        tv, st, err = liquid(m, T, X11)
        check(passes(err))
        for t in TERMS
            push!(parts[t], RG * tv[t].Cv)
        end
        push!(parts["cp_cv"], st.cp - st.cv)          # C_p,res - C_V,res = (C_p - C_V) - R
        push!(cpres, st.cp)
    end
    sl = Dict(t => slope(tb, parts[t]) for t in keys(parts))
    full = slope(tb, cpres)
    sp = single_phase(m, P0, tb[1], X11).cpres                    # the property function of the scan, at one point
    ok = check(abs(sum(values(sl)) - full) < 1e-8 && abs(sp - cpres[1]) < 1e-8 * abs(sp))
    cps[n] = (sl = sl, full = full, mid = Dict(t => sum(parts[t]) / length(parts[t]) for t in keys(parts)))
    @printf("   %-3s hs %+.3f  disp %+.3f  chain %+.3f  assoc %+.3f  Cp-Cv %+.3f  sum %+.4f  full %+.4f J/mol/K2  %s\n", n,
            sl["hs"], sl["disp"], sl["chain"], sl["assoc"], sl["cp_cv"], sum(values(sl)), full, ok ? "ok" : "PROBLEM")
end
out = joinpath(HERE, "CSV", "terms_cp_slope.csv")
open(out, "w") do io
    println(io, "# slope of C_p,res of LM:CA 1:1 at 0.1 MPa and the temperatures of Bergua et al. from 293 to 333.2 K (least ",
            "squares, as in task 2), split into C_V of each term and C_p - C_V - R (part cp_cv); mean = the mean value over ",
            "these temperatures (tools/term_contributions.jl)")
    println(io, "set,part,slope_J_mol_K2,mean_J_mol_K")
    for n in SETS, t in (TERMS..., "cp_cv")
        @printf(io, "%s,%s,%.6g,%.6g\n", n, t, cps[n].sl[t], cps[n].mid[t])
    end
end
println("   written: ", normpath(out))

# ------------------------------------------------------------------ 3. enthalpy of vaporization from ln f_i
# ln f_i = ln(x_i R T/v) + sum_t mu_t,i/RT; Delta H_i = -R d ln f_i/d(1/T) (least squares at the four temperatures of
# Dietz et al.), split into the ideal part and the terms
function lsq_slope(x, y)
    xm, ym = sum(x) / length(x), sum(y) / length(y)
    return sum((x .- xm) .* (y .- ym)) / sum(abs2, x .- xm)
end
println("\n3. enthalpy of vaporization of each species from ln f_i against 1/T at ", join(T_DIETZ, ", "), " K (kJ/mol), ",
        "split into the ideal part and the terms:")
dH = Dict{String,Any}()
for n in SETS
    inv = 1 ./ T_DIETZ
    parts = Dict{String,Vector{Float64}}()
    for (sp, k) in (("LM", :muLM), ("CA", :muCA))
        xi = sp == "LM" ? X11[1] : X11[2]
        parts["ideal_" * sp] = [log(xi * RG * T / res[(n, T)][2].v) for T in T_DIETZ]
        for t in TERMS
            parts[t * "_" * sp] = [getfield(res[(n, T)][1][t], k) for T in T_DIETZ]
        end
    end
    d = Dict(k => -RG * lsq_slope(inv, v) / 1000 for (k, v) in parts)
    lnf = Dict(sp => [log(getfield(res[(n, T)][2], sp == "LM" ? :fLM : :fCA)) for T in T_DIETZ] for sp in ("LM", "CA"))
    for sp in ("LM", "CA")
        tot = -RG * lsq_slope(inv, lnf[sp]) / 1000
        sm = d["ideal_" * sp] + sum(d[t * "_" * sp] for t in TERMS)
        check(abs(tot - sm) < 1e-6)
        d["sum_" * sp] = sm
    end
    dH[n] = d
    @printf("   %-3s LM: ideal %5.2f hs %6.2f disp %6.2f chain %6.2f assoc %6.2f sum %6.2f | CA: ideal %5.2f hs %6.2f disp %6.2f chain %6.2f assoc %6.2f sum %6.2f\n",
            n, d["ideal_LM"], d["hs_LM"], d["disp_LM"], d["chain_LM"], d["assoc_LM"], d["sum_LM"],
            d["ideal_CA"], d["hs_CA"], d["disp_CA"], d["chain_CA"], d["assoc_CA"], d["sum_CA"])
end
out = joinpath(HERE, "CSV", "terms_dH.csv")
open(out, "w") do io
    println(io, "# enthalpy of vaporization of LM and CA from LM:CA 1:1 (kJ/mol): -R d ln f_i/d(1/T), least squares at ",
            join(T_DIETZ, ", "), " K, with f_i = x_i R T/v exp(mu_i^res/RT) of the liquid at 0.1 MPa, split into the ideal part ",
            "ln(x_i R T/v) and the terms of mu_i^res (tools/term_contributions.jl)")
    println(io, "set,part,dH_LM_kJ_mol,dH_CA_kJ_mol")
    for n in SETS, t in ("ideal", TERMS..., "sum")
        @printf(io, "%s,%s,%.6g,%.6g\n", n, t, dH[n][t * "_LM"], dH[n][t * "_CA"])
    end
end
println("   written: ", normpath(out))

# the fugacities of the liquid against the bubble-point partial pressures of task 2 (CSV/candidates_psat.csv)
ps = read_table(joinpath(HERE, "CSV", "candidates_psat.csv"))
psn = column(ps, "name"; T = String)
println("\n   fugacity of each species in the liquid at 0.1 MPa over its partial pressure at the bubble point (task 2):")
for n in SETS
    k = findfirst(==("bin_" * n), psn)
    k === nothing && continue
    rl = [res[(n, T)][2].fLM / column(ps, "pLM_$(round(Int, T))")[k] for T in T_DIETZ]
    rc = [res[(n, T)][2].fCA / column(ps, "pCA_$(round(Int, T))")[k] for T in T_DIETZ]
    @printf("   %-3s LM %s   CA %s\n", n, join([@sprintf("%.3f", r) for r in rl], " "), join([@sprintf("%.3g", r) for r in rc], " "))
end

# ------------------------------------------------------------------ 4. C_V of the association term against T
println("\n4. C_V of the association term against T: isochoric at the molar volume of the liquid at 298.15 K (150-900 K) ",
        "and along the 0.1 MPa isobar (240-460 K)")
function cv_assoc(m, v, T, x)
    f(TT) = aterm(m, "assoc", v, TT, x)
    g = ForwardDiff.derivative(f, T)
    h2 = ForwardDiff.derivative(TT -> ForwardDiff.derivative(f, TT), T)
    Xs = CL.X(m, v, T, x)
    return -2T * g - T^2 * h2, x[1] * sum(Xs[1]) / 2 + x[2] * sum(Xs[2]) / 2
end
out = joinpath(HERE, "CSV", "terms_cv_assoc.csv")
open(out, "w") do io
    println(io, "# C_V of the association term over R (per mole of LM:CA 1:1) and the nonbonded fraction X of all sites, ",
            "isochoric at the molar volume of the liquid at 298.15 K and 0.1 MPa, and along the 0.1 MPa isobar (liquid root) ",
            "(tools/term_contributions.jl)")
    println(io, "set,path,T_K,v_cm3_mol,Cv_assoc_R,X_all")
    for n in SETS
        m = model_at(tmpl, ZC[n])
        v0 = res[(n, T_REF)][2].v
        peak = (0.0, NaN)
        for T in 150.0:5.0:900.0
            c, X = try
                cv_assoc(m, v0, T, X11)
            catch
                (NaN, NaN)
            end
            @printf(io, "%s,isochoric,%.2f,%.8g,%.8g,%.8g\n", n, T, v0 * 1e6, c, X)
            isfinite(c) && c > peak[1] && (peak = (c, T))
        end
        for T in 240.0:5.0:460.0
            v = vliq(m, P0, T, X11)
            c, X = isfinite(v) ? cv_assoc(m, v, T, X11) : (NaN, NaN)
            @printf(io, "%s,isobaric,%.2f,%.8g,%.8g,%.8g\n", n, T, v * 1e6, c, X)
        end
        @printf("   %-3s isochoric peak C_V,assoc/R = %.3f at %.0f K\n", n, peak[1], peak[2])
    end
end
println("   written: ", normpath(out))

# ------------------------------------------------------------------ 5. the eligible points of the scan and the promising sets
println("\n5. eligible points of the scan within S_ref and the promising sets, LM:CA 1:1, 0.1 MPa, 298.15 K (terms) and ",
        "333 K (fugacities):")
ev = read_table(joinpath(HERE, "CSV", "scan_eval.csv"))
el = column(ev, "eligible"; T = String) .== "true"
pr = read_table(joinpath(HERE, "CSV", "promising.csv"))
rows = Any[]
for i in findall(el)
    push!(rows, ("scan", column(ev, "start"; T = Int)[i], 0, NaN, column(ev, "X_class"; T = Int)[i], "true",
                 [column(ev, k)[i] for k in ZNAMES]))
end
for i in eachindex(column(pr, "start"; T = Int))
    push!(rows, ("promising", column(pr, "start"; T = Int)[i], column(pr, "job"; T = Int)[i], column(pr, "w")[i],
                 column(pr, "X_class"; T = Int)[i], column(pr, "eligible"; T = String)[i], [column(pr, k)[i] for k in ZNAMES]))
end
nrow = length(rows)
out5 = Vector{Any}(undef, nrow)
t0 = time()
Threads.@threads :dynamic for k in 1:nrow
    out5[k] = try
        m = model_at(tmpl, rows[k][7])
        tv, st, err = liquid(m, T_REF, X11)
        tv3, st3, err3 = liquid(m, 333.0, X11)
        (tv = tv, st = st, tv3 = tv3, f333 = (st3.fLM, st3.fCA), err = map(max, err, err3),
         ad_fd = max(st.ad_fd, st3.ad_fd))
    catch e
        nothing
    end
end
nfail = count(isnothing, out5)
worst = reduce((w, o) -> map(max, w, o.err), filter(!isnothing, out5); init = (a = 0.0, kT = 0.0, alpha = 0.0, cv = 0.0, mu = 0.0))
@printf("   %d sets (%d eligible scan points, %d promising sets) in %.0f s; failed: %d\n", nrow, count(el), nrow - count(el),
        time() - t0, nfail)
@printf("   largest errors of the sums: a %.1e  kT %.1e  alpha %.1e  Cv %.1e  mu %.1e  %s\n", worst.a, worst.kT, worst.alpha,
        worst.cv, worst.mu, check(passes(worst) && nfail == 0) ? "ok" : "PROBLEM")
kw = argmax(k -> out5[k] === nothing ? -Inf : out5[k].ad_fd, 1:nrow)
@printf("   largest difference of ForwardDiff to the differences in mu_res/RT (reported only): %.1e, at %s start %d ",
        out5[kw].ad_fd, rows[kw][1], rows[kw][2])
@printf("(X_LM %.1e, X_CA %.1e at 298.15 K); %d of %d sets above 1e-6\n", out5[kw].st.XLM, out5[kw].st.XCA,
        count(o -> o !== nothing && o.ad_fd > 1e-6, out5), nrow)
out = joinpath(HERE, "CSV", "terms_scan.csv")
open(out, "w") do io
    println(io, "# eligible points of the scan within S_ref (CSV/scan_eval.csv) and the promising sets (CSV/promising.csv): ",
            "contributions of the terms in LM:CA 1:1 at 0.1 MPa and 298.15 K (definitions in CSV/terms_candidates.csv), the ",
            "residual chemical potentials of each term at 333 K (mu333_*) and the fugacities of LM and CA in the liquid at 333 K ",
            "(tools/term_contributions.jl)")
    hdr = ["source", "start", "job", "w", "X_class", "eligible", "eta", "mbar", "bonds_per_molecule", "monomer_LM", "monomer_CA",
           "kappaT_1_GPa", "alpha_1_K"]
    for q in ("a", "Z", "K", "U_RT", "mu_LM_RT", "mu_CA_RT", "mu333_LM_RT", "mu333_CA_RT"), t in TERMS
        push!(hdr, "$(q)_$t")
    end
    append!(hdr, ["fLM_333_Pa", "fCA_333_Pa"])
    println(io, join(hdr, ","))
    for (r, o) in zip(rows, out5)
        o === nothing && continue
        vals = Any[r[1], r[2], r[3], r[4], r[5], r[6]]
        s = o.st
        append!(vals, [@sprintf("%.6g", x) for x in (s.eta, s.mbar, s.bonds)])
        append!(vals, [@sprintf("%.6e", x) for x in (s.monLM, s.monCA)])
        append!(vals, [@sprintf("%.6g", s.kT * 1e9), @sprintf("%.6e", s.alpha)])
        for q in (:a, :Z, :K, :U, :muLM, :muCA), t in TERMS
            push!(vals, @sprintf("%.6g", getfield(o.tv[t], q)))
        end
        for q in (:muLM, :muCA), t in TERMS
            push!(vals, @sprintf("%.6g", getfield(o.tv3[t], q)))
        end
        append!(vals, [@sprintf("%.6e", o.f333[1]), @sprintf("%.6e", o.f333[2])])
        println(io, join(string.(vals), ","))
    end
end
println("   written: ", normpath(out))

# summary over the eligible scan points
sc = [o for (r, o) in zip(rows, out5) if r[1] == "scan" && o !== nothing]
sha = [100 * o.tv["assoc"].a / sum(o.tv[t].a for t in TERMS) for o in sc]
shK = [100 * abs(o.tv["assoc"].K) / (1 + sum(o.tv[t].K for t in TERMS)) for o in sc]
shZ = [o.tv["assoc"].Z for o in sc]
@printf("   eligible scan points: association share of a_res %.1f to %.1f %%; |K_assoc| over 1 + sum K at most %.2f %%; ",
        minimum(sha), maximum(sha), maximum(shK))
@printf("Z_assoc %.2f to %.2f\n", minimum(shZ), maximum(shZ))
for t in TERMS
    q = [o.tv[t].a / o.tv[t].Z for o in sc if t != "assoc" || o.st.bonds > 0.3]
    sq = sort(q)
    @printf("   a_%s/Z_%s over the eligible scan points%s: %.2f to %.2f, median %.2f\n", t, t,
            t == "assoc" ? " with more than 0.3 bonds per molecule" : "", sq[1], sq[end], sq[(length(sq) + 1) ÷ 2])
end

println("\nAll checks passed: ", ok_all)
