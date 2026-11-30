# Verification of the results of this folder by independent routes (group 4 of
# reports/2026-11-13-TODO-EntropyScaling-binary-LM-CA.md):
#   1. versions of EntropyScaling and Clapeyron;
#   2. the full fit of each candidate redone with an own implementation of the scaling (Rosenfeld and plus scaling,
#      Wilke's rule for Y0+min, the correlation), without the package's scaling functions; the viscosities must equal
#      those of CSV/es_points.csv, and the sigmoid W of the framework must vanish at every point;
#   3. Y0+min of every species with a minimum, recomputed with Neufeld's collision integral (constants of Neufeld et
#      al. 1972, typed here) and central differences of B(T), against CSV/zero_density.csv (Kim-Monroe, ForwardDiff);
#   4. the package's Kim-Monroe Omega22 against Neufeld's for 0.3 <= T* <= 100;
#   5. the slope of the isomorphs (dT/dp)_sres by following s_res = const with Newton steps, against CSV/pressure_terms.csv;
#   6. the Joback ideal-gas heat capacity computed by hand from the group values of Joback and Reid (1987), against
#      CSV/cp_res_check.csv;
#   7. the c_p,res required by the data by bisection on the full equation, against the closed form of CSV/pressure_terms.csv;
#   8. the measured pressure effect recomputed from CSV/raw-visc-data.csv.
# Run from this folder:
#   julia --project=julia_env tools/verify_es.jl > logs/verify_es.log
include(joinpath(@__DIR__, "..", "es_bin_common.jl"))
import Pkg
using Dates

println("================ verify_es.jl: ", Dates.format(now(), "yyyy-mm-ddTHH:MM:SS"), " ================")
ok = Bool[]
check(name, cond) = (push!(ok, cond); @printf("  %-108s %s\n", name, cond ? "ok" : "FAILED"))
HERE = normpath(joinpath(@__DIR__, ".."))
csv(name) = read_table(joinpath(HERE, "CSV", name))
runs = load_visc(joinpath(HERE, "CSV", "raw-visc-data.csv"))
const NA_, KB_ = 6.02214076e23, 1.380649e-23

println("\n1. Versions")
deps = Pkg.dependencies()
dv(name) = only(v for v in values(deps) if v.name == name)
check("EntropyScaling $(dv("EntropyScaling").version) is 0.4.1", dv("EntropyScaling").version == v"0.4.1")
check("Clapeyron $(dv("Clapeyron").version) is the development copy $(pkgdir(Clapeyron))", dv("Clapeyron").is_tracking_path)

println("\n2. Full fit with an own implementation of the scaling")
P = csv("es_points.csv")
pc, pv, prun, pT = column(P, "candidate"; T = String), column(P, "variant"; T = String), column(P, "run"; T = String), column(P, "T_K")
peta = column(P, "eta_model_mPa_s")
ZD = csv("zero_density.csv")
wilke(Y, M, x) = sum(x[i] * Y[i] / sum(x[j] * (1 + sqrt(Y[i] / Y[j]) * (M[j] / M[i])^0.25)^2 / sqrt(8 * (1 + M[i] / M[j])) for j in 1:2) for i in 1:2)
basis(s) = (d = 1 - 1.6386 * log1p(s) + 1.3923 * s; [log1p(s), s, s^2, s^3] ./ d)
for n in CANDIDATES
    m = load_candidate(n)
    M = m.params.Mw.values .* 1e-3                      # kg/mol
    seg = m.params.segment.values
    k = [findfirst(i -> column(ZD, "candidate"; T = String)[i] == n && column(ZD, "species"; T = String)[i] == s, 1:length(ZD[2]))
         for s in (species_label(n, 1), species_label(n, 2))]
    Y0 = column(ZD, "Y0min_used")[k]
    pts = [(r, kk) for r in runs for kk in eachindex(r.T)]
    rows = map(pts) do (r, kk)
        T, x = r.T[kk], r.x
        V = volume(m, r.p, T, x; phase = :liquid)
        s = CL.VT_entropy_res(m, V, T, x)
        ss = -s / (8.31446261815324 * sum(x .* seg))
        Mm = sum(x .* M)
        ηplus = r.eta[kk] / ((NA_ / V)^(2 / 3) * sqrt(Mm / NA_ * KB_ * T)) * (-s / 8.31446261815324)^(2 / 3)
        W = 1 / (1 + exp(20 * (ss - 0.5)))
        (r = r, kk = kk, T = T, x = x, V = V, s = s, ss = ss, lnY = log(ηplus) - log(wilke(Y0, M, x)), W = W, Mm = Mm)
    end
    one = [q for q in rows if q.r.p == 1e5]
    A = reduce(vcat, permutedims.([vcat(q.x[1] .* basis(q.ss), q.x[2] .* basis(q.ss)) for q in one]))
    a = A \ [q.lnY for q in one]
    worst = 0.0
    for q in rows
        lnY = q.x[1] * sum(a[1:4] .* basis(q.ss)) + q.x[2] * sum(a[5:8] .* basis(q.ss))
        η = exp(lnY) * wilke(Y0, M, q.x) * (NA_ / q.V)^(2 / 3) * sqrt(q.Mm / NA_ * KB_ * q.T) / (-q.s / 8.31446261815324)^(2 / 3)
        i = findfirst(j -> pc[j] == n && pv[j] == "full" && prun[j] == q.r.name && pT[j] == q.T, eachindex(pc))
        worst = max(worst, abs(1e3 * η / peta[i] - 1))
    end
    check(@sprintf("%-3s own scaling and fit reproduce the viscosities of es_points.csv at all %d points (largest %.1e); largest W %.1e", n,
                   length(rows), worst, maximum(q.W for q in rows)), worst < 1e-8 && maximum(q.W for q in rows) < 1e-15)
end

println("\n3. Y0+min with Neufeld's collision integral and differences of B(T)")
neufeld22(t) = 1.16145 * t^(-0.14874) + 0.52487 * exp(-0.77320 * t) + 2.16178 * exp(-2.43787 * t)
for (i, cand) in enumerate(column(ZD, "candidate"; T = String))
    column(ZD, "bd_status"; T = String)[i] == "interior" || continue
    sp = column(ZD, "species"; T = String)[i]
    m = load_candidate(cand)
    pe = CL.split_model(m)[startswith(sp, "LM") ? 1 : 2]
    σ, ε = column(ZD, "sigma_CE_A")[i] * 1e-10, column(ZD, "eps_CE_K")[i]
    function y0(T)
        h = 1e-3 * T
        Bm(t) = CL.second_virial_coefficient(pe, t) / NA_
        dTB = Bm(T) + T * (Bm(T + h) - Bm(T - h)) / (2h)
        return 5 / (16 * sqrt(pi)) * dTB^(2 / 3) / (σ^2 * neufeld22(T / ε))
    end
    Tmin = column(ZD, "bd_Tmin_K")[i]
    Ts = range(0.7 * Tmin, 1.3 * Tmin, length = 601)
    ys = y0.(Ts)
    j = argmin(ys)
    rel = abs(ys[j] / column(ZD, "Y0min_used")[i] - 1)
    # only the value of the minimum enters the framework; its temperature is shown for information (flat minima)
    check(@sprintf("%-10s Y0+min with Neufeld %.5f, used %.5f (relative difference %.1e; minimum at %.0f K, used %.0f K)", sp, ys[j],
                   column(ZD, "Y0min_used")[i], rel, Ts[j], Tmin), rel < 5e-3)
end

println("\n4. The package's Kim-Monroe Omega22 against Neufeld's")
ts = 10 .^ range(log10(0.3), 2, length = 400)
dev = maximum(abs.(ES.Ω_22.(ts) ./ neufeld22.(ts) .- 1))
check(@sprintf("Kim-Monroe and Neufeld Omega22 agree within %.2f %% for 0.3 <= T* <= 100", 100 * dev), dev < 5e-3)
dpk = maximum(abs.(ES.Ω_22_neufeld.(ts) ./ neufeld22.(ts) .- 1))
@printf("  note: the package's optional Ω_22_neufeld differs from Neufeld's equation by up to %.0f %% (its first constant is 1.6145, Neufeld's 1.16145); this work uses the default Kim-Monroe integral\n", 100 * dpk)

println("\n5. Slope of the isomorphs by following s_res = const")
PT = csv("pressure_terms.csv")
for n in CANDIDATES, mx in ("1:1", "1:2")
    m = load_candidate(n)
    x = mx == "1:1" ? [0.5, 0.5] : [1 / 3, 2 / 3]
    T0, p0 = 313.15, 25.5e5
    sr(p, T) = CL.VT_entropy_res(m, volume(m, p, T, x; phase = :liquid), T, x)
    s0 = sr(p0, T0)
    slopes = map((-1e5, 1e5)) do dp
        T = T0
        for _ in 1:20
            f = sr(p0 + dp, T) - s0
            d = (sr(p0 + dp, T + 1e-3) - sr(p0 + dp, T - 1e-3)) / 2e-3
            T -= f / d
            abs(f) < 1e-12 && break
        end
        (T - T0) / dp
    end
    slope = (slopes[1] + slopes[2]) / 2
    i = findfirst(j -> column(PT, "candidate"; T = String)[j] == n && column(PT, "mixture"; T = String)[j] == mx && column(PT, "T_K")[j] == T0, 1:length(PT[2]))
    rel = abs(1e6 * slope / column(PT, "dTdp_sres_K_MPa")[i] - 1)
    check(@sprintf("%-3s %-4s 313.15 K, 25.5 bar: (dT/dp)_sres %.5f K/MPa along s_res = const, %.5f in pressure_terms.csv (%.1e)", n, mx,
                   1e6 * slope, column(PT, "dTdp_sres_K_MPa")[i], rel), rel < 1e-4)
end

println("\n6. Joback ideal-gas heat capacity by hand (Joback and Reid 1987: a, b, c, d of each group)")
G = Dict("-CH3" => (1.95e1, -8.08e-3, 1.53e-4, -9.67e-8), "-CH2-" => (-9.09e-1, 9.50e-2, -5.44e-5, 1.19e-8),
         ">CH-" => (-2.30e1, 2.04e-1, -2.65e-4, 1.20e-7), "ring-CH2-" => (-6.03, 8.54e-2, -8.00e-6, -1.80e-8),
         "ring>CH-" => (-2.05e1, 1.62e-1, -1.60e-4, 6.24e-8), "-OH (alcohol)" => (2.57e1, -6.91e-2, 1.77e-4, -9.88e-8),
         "-COOH (acid)" => (2.41e1, 4.27e-2, 8.04e-5, -6.87e-8))
function joback_cp(groups, T)
    s = [sum(nk * G[g][k] for (g, nk) in groups) for k in 1:4]
    return s[1] - 37.93 + (s[2] + 0.210) * T + (s[3] - 3.91e-4) * T^2 + (s[4] + 2.06e-7) * T^3
end
menthol = ["-CH3" => 3, ">CH-" => 1, "ring-CH2-" => 3, "ring>CH-" => 3, "-OH (alcohol)" => 1]
decanoic = ["-CH3" => 1, "-CH2-" => 8, "-COOH (acid)" => 1]
CP = csv("cp_res_check.csv")
for T in (298.15, 333.15)
    i = findfirst(j -> column(CP, "mixture"; T = String)[j] == "1:1" && column(CP, "T_K")[j] == T, 1:length(CP[2]))
    a, b = joback_cp(menthol, T), joback_cp(decanoic, T)
    rel = max(abs(a / column(CP, "cp_ig_LM_J_mol_K")[i] - 1), abs(b / column(CP, "cp_ig_CA_J_mol_K")[i] - 1))
    check(@sprintf("%.2f K: menthol %.3f, decanoic acid %.3f J/mol/K by hand; Clapeyron's JobackIdeal within %.1e", T, a, b, rel), rel < 1e-6)
end

println("\n7. c_p,res required by the data: bisection on the full equation")
for mx in MIXTURES, T in (293.15, 313.15, 333.15)
    i = findfirst(j -> column(PT, "candidate"; T = String)[j] == CANDIDATES[1] && column(PT, "mixture"; T = String)[j] == mx && column(PT, "T_K")[j] == T, 1:length(PT[2]))
    g(c) = column(PT, c)[i]
    V, α, κ, ST, Sp = g("V_m3_mol"), g("alpha_p_1_K"), g("kappa_T_1_Pa"), g("dlneta_dT_data_1_K"), 1e-6 * g("dlneta_dp_data_1_MPa")
    Rg = 8.31446261815324
    # predicted pressure coefficient of entropy scaling with c_p,res = c: the T and p derivatives of s_res and the scaling
    function Sp_of(c)
        a_ = (c + Rg) / T - Rg * α                       # (ds_res/dT)_p
        b_ = -(V * α - Rg * κ)                           # (ds_res/dp)_T
        Ltt = ST + (2 / 3) * α - 1 / (2T)                 # (d ln eta~/dT)_p, measured
        return (2 / 3) * κ + Ltt * b_ / a_
    end
    lo, hi = 10.0, 2000.0
    for _ in 1:200
        mid = (lo + hi) / 2
        (Sp_of(mid) - Sp) * (Sp_of(lo) - Sp) > 0 ? (lo = mid) : (hi = mid)
    end
    rel = abs((lo + hi) / 2 / g("cp_res_required_J_mol_K") - 1)
    check(@sprintf("B %-6s %.2f K: required c_p,res %.3f by bisection, %.3f in pressure_terms.csv (%.1e)", mx, T, (lo + hi) / 2,
                   g("cp_res_required_J_mol_K"), rel), rel < 1e-8)
end

println("\n8. Measured pressure effect from the data file")
worst = 0.0
for mx in MIXTURES
    r1, r50 = run_of(runs, mx, 1), run_of(runs, mx, 50)
    for (k, T) in enumerate(r1.T)
        i = findfirst(j -> column(PT, "candidate"; T = String)[j] == "E" && column(PT, "mixture"; T = String)[j] == mx && column(PT, "T_K")[j] == T, 1:length(PT[2]))
        global worst = max(worst, abs(100 * (r50.eta[k] / r1.eta[k] - 1) - column(PT, "effect_data_pct")[i]))
    end
end
check(@sprintf("pressure effect of the 18 pairs equals effect_data_pct of pressure_terms.csv (largest difference %.1e percentage points)", worst), worst < 1e-8)

println("\nAll checks passed: ", all(ok), " (", count(ok), " of ", length(ok), ")")
