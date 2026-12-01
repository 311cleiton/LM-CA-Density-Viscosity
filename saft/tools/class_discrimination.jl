# WHICH MEASUREMENT SEPARATES THE CLASSES OF ASSOCIATION: task 2.4 of reports/2026-11-30-TODO-manuscript-v03-LM-CA.md
# (group 17 of TODO.md).
#
# This script evaluates, for every eligible set of the scan
# (within S_ref, CSV/scan_eval.csv), for the parameter sets of CSV/parameter_sets.csv and for the sets of
# CSV/typical_sets.csv (task 2.1, if present), properties that the fits do not use and that literature data cover:
#   - the solid-liquid equilibrium of L-menthol + capric acid (Martins et al. 2018, CSV/martins2018_sle_LM_CA.csv): the
#     liquidus temperature at each composition of the data, from ln(x_i gamma_i) = (dH_m,i/R)(1/T_m,i - 1/T) with the
#     activity coefficient of the set (pure subcooled liquid as reference, 0.1 MPa) and the melting properties of the
#     paper; AAD in K against the data, and the same for an ideal solution (gamma = 1);
#   - kappa_T of LM:CA 1:1 from 0.1 to 60 MPa against the values that Sas et al. (2021) derived from their densities of
#     DL-menthol + decanoic acid 1:1 (CSV/sas2021_Mth_Dec.csv): mean RD at 5 MPa and at 60 MPa, 293.15-343.15 K;
#   - the excess enthalpy of LM:CA 1:1 at 298.15 K and 0.1 MPa (no data: a candidate measurement);
#   - the slope of C_p,m at 293-333 K (from CSV/scan_eval.csv, Bergua et al.).
# For each property the summary gives, by class, the median and the 10-90 % range over the eligible sets, and over those
# whose mean RD of kappa_T lies within 10 % (both mixtures).
#
# Run from this folder:
#   julia -t 8 --project=julia_env tools/class_discrimination.jl > logs/class_discrimination.log
# Writes CSV/class_discrimination.csv.
include(joinpath(@__DIR__, "..", "bin_common.jl"))
include(joinpath(@__DIR__, "..", "bin_eval.jl"))             # lnphi_liquid
using Dates

const HERE = normpath(joinpath(@__DIR__, ".."))
csv(f) = joinpath(HERE, "CSV", f)
const RG = CL.Rgas()
const P0 = 1e5
const MELT = Dict("LM" => (Tm = 315.68, dH = 12890.0), "CA" => (Tm = 304.75, dH = 27500.0))   # Martins et al., Table 1
const T_SAS = [293.15, 303.15, 313.15, 323.15, 333.15, 343.15]
println("================ CLASS DISCRIMINATION: saft (p03-viscosity) ================")
println(now(), "  Clapeyron ", pkgversion(Clapeyron), "; threads: ", Threads.nthreads())
ok_all = true
check(ok, what) = (global ok_all &= ok; println(ok ? "  ok       " : "  PROBLEM  ", what); ok)
tmpl = make_template()

# ------------------------------------------------------------------ data
sle = read_table(csv("martins2018_sle_LM_CA.csv"))
SLE = [(xCA = column(sle, "x_CA")[k], T = column(sle, "T_K")[k], solid = column(sle, "solid"; T = String)[k],
        g = column(sle, "gamma_published")[k]) for k in eachindex(column(sle, "x_CA"))]
SLE = filter(s -> 0 < s.xCA < 1, SLE)                     # the pure components are the melting points themselves
sas = read_table(csv("sas2021_Mth_Dec.csv"))
SAS = Dict((column(sas, "T_K")[k], column(sas, "p_MPa")[k]) => column(sas, "kappaT_1_GPa")[k] for k in eachindex(column(sas, "T_K")))
# the activity coefficients that Martins et al. computed follow from the same equation (no heat-capacity term), to the
# two decimals with which the paper gives x and gamma (a change of x by 0.005 changes gamma by up to 0.011)
gcalc(s) = (sp = s.solid; xi = sp == "LM" ? 1 - s.xCA : s.xCA; exp(MELT[sp].dH / RG * (1 / MELT[sp].Tm - 1 / s.T)) / xi)
check(maximum(abs(gcalc(s) - s.g) for s in SLE) < 0.011,
      @sprintf("the published activity coefficients follow from the data and the melting properties (largest difference %.3f)",
               maximum(abs(gcalc(s) - s.g) for s in SLE)))

# ------------------------------------------------------------------ properties of one set
lngamma(m, p, T, x, i) = (lm = lnphi_liquid(m, p, T, x); lp = lnphi_liquid(m, p, T, i == 1 ? [1.0, 0.0] : [0.0, 1.0]); lm[i] - lp[i])
# liquidus temperature at the composition of point s: root of F(T) = ln(x_i gamma_i(T)) - (dH/R)(1/T_m - 1/T), by
# bisection between 200 K and T_m (F > 0 at low T, F < 0 near T_m for x_i < 1); NaN without a sign change
function liquidus(m, s; ideal = false)
    i = s.solid == "LM" ? 1 : 2
    x = [1 - s.xCA, s.xCA]
    xi = x[i]
    mp = MELT[s.solid]
    F(T) = log(xi) + (ideal ? 0.0 : lngamma(m, P0, T, x, i)) - mp.dH / RG * (1 / mp.Tm - 1 / T)
    a, b = 200.0, mp.Tm - 1e-6
    fa, fb = F(a), F(b)
    (isfinite(fa) && isfinite(fb) && fa * fb < 0) || return NaN
    for _ in 1:60
        c = (a + b) / 2
        fc = F(c)
        isfinite(fc) || return NaN
        (fa * fc <= 0) ? (b = c; fb = fc) : (a = c; fa = fc)
        b - a < 1e-4 && break
    end
    return (a + b) / 2
end
function hexcess(m, T, x)
    H(z) = (V = vliq(m, P0, T, z); isfinite(V) ? CL.VT_enthalpy(m, V, T, z) : NaN)
    return H(x) - x[1] * H([1.0, 0.0]) - x[2] * H([0.0, 1.0])
end
function kappa_rd(m, p_MPa)
    v = Float64[]
    for T in T_SAS
        V = vliq(m, p_MPa * 1e6, T, [0.5, 0.5])
        isfinite(V) || return NaN
        push!(v, 100 * (1e9 * CL.VT_isothermal_compressibility(m, V, T, [0.5, 0.5]) / SAS[(T, p_MPa)] - 1))
    end
    return sum(v) / length(v)
end
function props(z)
    m = model_at(tmpl, z)
    Tl = [liquidus(m, s) for s in SLE]
    dev = Tl .- [s.T for s in SLE]
    br(sp) = [k for k in eachindex(SLE) if SLE[k].solid == sp]
    aad(k) = all(isfinite, dev[k]) ? sum(abs, dev[k]) / length(k) : NaN
    return (aad = aad(eachindex(SLE)), aad_LM = aad(br("LM")), aad_CA = aad(br("CA")),
            msd_LM = all(isfinite, dev[br("LM")]) ? sum(dev[br("LM")]) / length(br("LM")) : NaN,
            msd_CA = all(isfinite, dev[br("CA")]) ? sum(dev[br("CA")]) / length(br("CA")) : NaN,
            hE = hexcess(m, 298.15, [0.5, 0.5]), kT5 = kappa_rd(m, 5.0), kT60 = kappa_rd(m, 60.0))
end

# ideal solution, and a check of the pure-component limit of lngamma
mid = Dict(n => column(read_table(csv("parameter_sets.csv")), n)[findfirst(==("B"), column(read_table(csv("parameter_sets.csv")), "group"; T = String))] for n in ZNAMES)
mB = model_at(tmpl, [mid[n] for n in ZNAMES])
check(abs(lngamma(mB, P0, 300.0, [1 - 1e-9, 1e-9], 1)) < 1e-6, "ln gamma of LM tends to 0 in pure LM (set B, 300 K)")
Tid = [liquidus(mB, s; ideal = true) for s in SLE]
aad_ideal = sum(abs, Tid .- [s.T for s in SLE]) / length(SLE)
@printf("ideal solution: AAD of the liquidus %.2f K (menthol branch %.2f K, acid branch %.2f K)\n", aad_ideal,
        sum(abs, (Tid .- [s.T for s in SLE])[[k for k in eachindex(SLE) if SLE[k].solid == "LM"]]) / 4,
        sum(abs, (Tid .- [s.T for s in SLE])[[k for k in eachindex(SLE) if SLE[k].solid == "CA"]]) / 7)
flush(stdout)

# ------------------------------------------------------------------ the sets
se = read_table(csv("scan_eval.csv"))
el = findall(column(se, "eligible"; T = String) .== "true")
sets = Any[]
for k in el
    push!(sets, (src = "scan", id = string(column(se, "start"; T = Int)[k]), cls = column(se, "X_class"; T = Int)[k], X = column(se, "X_all")[k],
                 kt = (column(se, "RDkT_mean_1_1")[k] + column(se, "RDkT_mean_1_2")[k]) / 2, slope = column(se, "dCpdT_1_1")[k],
                 z = [column(se, n)[k] for n in ZNAMES]))
end
gt = read_table(csv("parameter_sets.csv"))
for (k, g) in enumerate(column(gt, "group"; T = String))
    g in ("0", "B", "D", "E", "A2") || continue
    push!(sets, (src = "set", id = g, cls = Int(column(gt, "X_class")[k]), X = column(gt, "X_all")[k],
                 kt = (column(gt, "RDkT_mean_1_1")[k] + column(gt, "RDkT_mean_1_2")[k]) / 2, slope = NaN, z = [column(gt, n)[k] for n in ZNAMES]))
end
if isfile(csv("typical_sets.csv"))
    ts = read_table(csv("typical_sets.csv"))
    for (k, n) in enumerate(column(ts, "name"; T = String))
        push!(sets, (src = "typical", id = n, cls = Int(column(ts, "X_class")[k]), X = column(ts, "X_all")[k],
                     kt = (column(ts, "RDkT_mean_1_1")[k] + column(ts, "RDkT_mean_1_2")[k]) / 2, slope = column(ts, "dCpdT_1_1")[k],
                     z = [column(ts, nm)[k] for nm in ZNAMES]))
    end
end
println("sets: ", length(sets), " (eligible scan sets within S_ref: ", length(el), ")")
flush(stdout)
res = Vector{Any}(undef, length(sets))
t0 = time()
Threads.@threads :dynamic for k in eachindex(sets)
    res[k] = try
        props(sets[k].z)
    catch
        (aad = NaN, aad_LM = NaN, aad_CA = NaN, msd_LM = NaN, msd_CA = NaN, hE = NaN, kT5 = NaN, kT60 = NaN)
    end
end
@printf("evaluated in %.1f min\n", (time() - t0) / 60)
open(csv("class_discrimination.csv"), "w") do io
    println(io, "# tools/class_discrimination.jl: properties not used by the fits, for the eligible scan sets (within S_ref), the parameter sets and the typical sets")
    println(io, "# SLE: liquidus of Martins et al. (2018), AAD and mean signed deviation (model - data) in K, menthol (LM) and acid (CA) branches; ideal solution: AAD ",
            @sprintf("%.3f", aad_ideal), " K")
    println(io, "# kT5_RD, kT60_RD: mean RD (%) of kappa_T of LM:CA 1:1 from Sas et al. (2021) at 5 and 60 MPa, 293.15-343.15 K; hE: excess enthalpy of LM:CA 1:1 at 298.15 K and 0.1 MPa (J/mol)")
    println(io, "source,id,X_class,X_all,RDkT_mean_Bergua,dCpdT_1_1,SLE_AAD_K,SLE_AAD_LM_K,SLE_AAD_CA_K,SLE_MSD_LM_K,SLE_MSD_CA_K,hE_J_mol,kT5_RD,kT60_RD")
    for (s, r) in zip(sets, res)
        @printf(io, "%s,%s,%d,%.6f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.3f,%.4f,%.4f\n", s.src, s.id, s.cls, s.X, s.kt, s.slope,
                r.aad, r.aad_LM, r.aad_CA, r.msd_LM, r.msd_CA, r.hE, r.kT5, r.kT60)
    end
end

# ------------------------------------------------------------------ summary
q(v, p) = (w = sort(filter(isfinite, v)); isempty(w) ? NaN : w[clamp(round(Int, p * (length(w) - 1)) + 1, 1, length(w))])
println("\nBy class (median, 10-90 % range); all eligible scan sets, then those with the mean RD of kappa_T within 10 %:")
for (lab, f) in (("SLE AAD (K)", r -> r.aad), ("SLE MSD menthol branch (K)", r -> r.msd_LM), ("SLE MSD acid branch (K)", r -> r.msd_CA),
                 ("excess enthalpy 1:1, 298 K (J/mol)", r -> r.hE), ("RD kappa_T vs Sas, 5 MPa (%)", r -> r.kT5),
                 ("RD kappa_T vs Sas, 60 MPa (%)", r -> r.kT60))
    println("  ", lab)
    for c in (2, 4, 5), near in (false, true)
        idx = [k for k in eachindex(sets) if sets[k].src == "scan" && sets[k].cls == c && (!near || abs(sets[k].kt) <= 10)]
        v = [f(res[k]) for k in idx]
        @printf("    class %s %-14s n %4d: %8.2f (%8.2f to %8.2f)\n", "ABCDE"[c], near ? "kappa_T 10 %" : "all", length(idx), q(v, 0.5), q(v, 0.1), q(v, 0.9))
    end
end
println("\nThe sets (SLE AAD in K; ideal solution $(round(aad_ideal; digits = 2)) K):")
for (s, r) in zip(sets, res)
    s.src == "scan" && continue
    @printf("  %-8s %-10s class %s, X %.3f: SLE AAD %.2f K (LM branch %.2f, MSD %+.2f; CA branch %.2f, MSD %+.2f); h_E %.0f J/mol; RD kappa_T vs Sas %+.1f %% (5 MPa), %+.1f %% (60 MPa)\n",
            s.src, s.id, s.cls > 0 ? "ABCDE"[s.cls] : '0', s.X, r.aad, r.aad_LM, r.msd_LM, r.aad_CA, r.msd_CA, r.hE, r.kT5, r.kT60)
end
println("\nAll checks passed: ", ok_all)
