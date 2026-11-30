# Evaluation of parameter sets of the binary model (task 2 of reports/2026-11-10-TODO-SAFTVRMie-map-Bergua-2022.md):
# the data of Bergua et al. (2022) and Dietz et al. (2019), the properties used by the choice of the promising sets
# (Section 4.4) and the vapor pressures of the complementary check (Section 4.5). Included after bin_common.jl.
#
# Contents:
#   tolerances  S_tolerances, X_CLASSES, xclass
#   data        BerguaMix, load_bergua, load_dietz
#   properties  bergua_props, kappa_objective, eval_point, psat_point
#
# The speed of sound of a model is computed with the measured C_p,m of Bergua et al. (Eq. (1) of the report of
# 10 November 2026 on the vapor pressure of Dietz et al.): kappa_S = kappa_T - T V_m alpha²/C_p,m, u = (rho kappa_S)^(-1/2),
# with kappa_T, alpha, rho and V_m of the model. It is also computed with the C_p,m of the model (residual + Joback).

const P_BERGUA = 0.1e6
const T_CPRES = (293.15, 313.15, 333.15)                    # temperatures at which C_p,res is stored (Section 4.3)

# the density tolerances: S_ref, the best of the 64 fits without association of PE_bin_density.jl, and the second tolerance, the
# objective of the repeatability of the density meter at every point (S_repeat of bin_common.jl)
function S_tolerances(file = joinpath(@__DIR__, "CSV", "fits_ref_noassoc.csv"))
    S_ref = minimum(filter(isfinite, column(read_table(file), "S")))
    return S_ref, S_repeat(load_density())
end

# classes of the nonbonded fraction of all sites in LM:CA 1:1 at 298.15 K and 1 bar (limits of case 2)
const X_CLASSES = [("X >= 0.99", 0.99, Inf), ("0.9 <= X < 0.99", 0.9, 0.99), ("0.5 <= X < 0.9", 0.5, 0.9),
                   ("0.1 <= X < 0.5", 0.1, 0.5), ("X < 0.1", -Inf, 0.1)]
xclass(X) = isfinite(X) ? findfirst(c -> c[2] <= X < c[3], X_CLASSES) : 0

# -------------------------
# DATA
# -------------------------
struct BerguaMix
    label::String          # "1:1" or "1:2" (LM:CA)
    x::Vector{Float64}     # mole fractions [LM, CA]
    T::Vector{Float64}     # [K]
    rho::Vector{Float64}   # [kg/m³]
    u::Vector{Float64}     # [m/s]
    Cp::Vector{Float64}    # [J/mol/K]
    alpha::Vector{Float64} # [1/K], from a quadratic fit of their rho(T)
    kT::Vector{Float64}    # [1/Pa]
    UkT::Vector{Float64}   # [1/Pa], expanded (k = 2)
    M::Float64             # [kg/mol], with MW of bin_common.jl
end

function load_bergua(file = joinpath(@__DIR__, "CSV", "bergua2022_LM_CA.csv"); labels = ("1:1", "1:2"))
    tab = read_table(file)
    lab = column(tab, "LMCA"; T = String)
    return map(collect(labels)) do l
        k = findall(==(l), lab)
        g(n) = column(tab, n)[k]
        xl = g("x_LM")[1]
        BerguaMix(l, [xl, 1 - xl], g("T_K"), g("rho_kg_m3"), g("u_m_s"), g("Cp_J_mol_K"), g("alpha_1_K"),
                  1e-9 .* g("kappaT_1_GPa"), 1e-9 .* g("U_kappaT_1_GPa"), (xl * MW[1] + (1 - xl) * MW[2]) * 1e-3)
    end
end

# Dietz et al., LM:CA 1:1: T [K], partial pressures of CA and menthol, total as printed and corrected [Pa]
function load_dietz(file = joinpath(@__DIR__, "CSV", "dietz2019_psat_LM1_CA1.csv"))
    tab = read_table(file)
    return (T = column(tab, "T_K"), pCA = column(tab, "P_CA_Pa"), pLM = column(tab, "P_men_Pa"),
            p = column(tab, "P_total_Pa"), pcorr = column(tab, "P_total_corr_Pa"))
end

# -------------------------
# PROPERTIES
# -------------------------
# properties of the model m at the temperatures of one composition of Bergua et al. (jb: Joback ideal-gas model)
function bergua_props(m, b::BerguaMix, jb)
    n = length(b.T)
    kT, al, rho, cpres, cp, u, ucp = (fill(NaN, n) for _ in 1:7)
    for i in 1:n
        sp = single_phase(m, P_BERGUA, b.T[i], b.x)
        kT[i], al[i], rho[i], cpres[i] = sp.kappaT, sp.alpha, sp.rho, sp.cpres
        cp[i] = cpres[i] + isobaric_heat_capacity(jb, P_BERGUA, b.T[i], b.x)
        Vm = b.M / rho[i]
        kS = kT[i] - b.T[i] * Vm * al[i]^2 / b.Cp[i]          # with the measured C_p,m
        u[i] = kS > 0 ? 1 / sqrt(rho[i] * kS) : NaN
        kS2 = kT[i] - b.T[i] * Vm * al[i]^2 / cp[i]           # with the C_p,m of the model (Joback)
        ucp[i] = kS2 > 0 && cp[i] > 0 ? 1 / sqrt(rho[i] * kS2) : NaN
    end
    return (kT = kT, alpha = al, rho = rho, cpres = cpres, cp = cp, u = u, u_cpmodel = ucp)
end

# S_kappa: mean of ln(kappa_T,model/kappa_T,exp)² over all points of all compositions
function kappa_objective(props, B)
    s, n = 0.0, 0
    for (pr, b) in zip(props, B), i in eachindex(b.T)
        s += log(pr.kT[i] / b.kT[i])^2
        n += 1
    end
    return isfinite(s) ? s / n : Inf
end

# slope of y over T by least squares, on the points with lo <= T <= hi
function slope(T, y; lo = 293.0, hi = 333.2)
    k = findall(t -> lo <= t <= hi, T)
    t, v = T[k], y[k]
    tm, vm = sum(t) / length(t), sum(v) / length(v)
    return sum((t .- tm) .* (v .- vm)) / sum(abs2, t .- tm)
end

# Stability of the liquid at every point of our density (condition 3 of Section 4.3), by the tangent-plane distance on
# a grid of trial compositions. For a binary the grid covers every trial phase, so no local search is needed, unlike
# Clapeyron's tpd.
#   - Second liquid: tpd(w) = sum_i w_i (ln w_i + ln phi_i(w) - ln z_i - ln phi_i(z)), both liquid roots, at the
#     compositions w of X_GRID. Unstable when the lowest tpd is below TPD_TOL (a margin for numerical noise).
#   - Vapor: the lowest tpd of an ideal-gas trial phase is -ln(sum_i z_i phi_i(z)), so the liquid boils when
#     sum_i z_i phi_i(z) > 1, that is when the bubble pressure exceeds the pressure.
# Returns (status, lowest tpd, its T, mixture and trial x_LM, largest sum z_i phi_i); status :stable, :unstable_liquid,
# :unstable_vapour or :failed (no liquid root at a measured point).
const TPD_TOL = -1e-4
const X_GRID  = vcat([1e-4, 1e-3, 0.005, 0.01], collect(0.025:0.025:0.975), [0.99, 0.995, 0.999, 1 - 1e-4])
function lnphi_liquid(m, p, T, w)
    V = vliq(m, p, T, w)
    isfinite(V) || return fill(NaN, length(w))
    return try
        first(CL.lnϕ(m, p, T, w; vol = V))
    catch
        fill(NaN, length(w))
    end
end
function stability(m, data; grid = X_GRID)
    worst = (tpd = Inf, T = NaN, mix = "", xw = NaN)
    pb = 0.0
    # the trial phases depend only on T and p, so they are computed once for all mixtures measured at that T and p
    for (p, T) in unique([(d.p, T) for d in data for T in d.T])
        lw = [lnphi_liquid(m, p, T, [xw, 1 - xw]) for xw in grid]
        for d in data
            (d.p == p && T in d.T) || continue
            lz = lnphi_liquid(m, p, T, d.x)
            all(isfinite, lz) || return merge((status = :failed,), worst, (pbubble_rel = NaN,))
            dz = log.(d.x) .+ lz
            pb = max(pb, sum(d.x .* exp.(lz)))
            for (k, xw) in enumerate(grid)
                all(isfinite, lw[k]) || continue
                w = [xw, 1 - xw]
                t = sum(w .* (log.(w) .+ lw[k] .- dz))
                t < worst.tpd && (worst = (tpd = t, T = T, mix = d.label, xw = xw))
            end
        end
    end
    status = worst.tpd < TPD_TOL ? :unstable_liquid : pb > 1 ? :unstable_vapour : :stable
    return merge((status = status,), worst, (pbubble_rel = pb,))
end

# everything the scan file needs at the parameter set z (Section 4.3), and the deviations from Bergua et al.
function eval_point(tmpl, z, data, B, jb, S_ref, S_tol2)
    m = model_at(tmpl, z)
    r = residuals_rel(tmpl, z, data)
    Smix, AARDmix, k = Float64[], Float64[], 0
    for d in data
        n = length(d.T)
        push!(Smix, sum(abs2, r[k+1:k+n]) / n)
        push!(AARDmix, 100 * sum(abs, r[k+1:k+n]) / n)
        k += n
    end
    S = sum(Smix)
    lo, hi = [BOUNDS_LO; BOUNDS_LO], [BOUNDS_HI; BOUNDS_HI]
    bnd_core = at_bound(z, lo, hi, (2, 3, 4, 8, 9, 10))    # sigma, epsilon, lambda_r: must be inside (decision 11)
    bnd_all = at_bound(z, lo, hi, 1:12)
    V = vliq(m, 1e5, 298.15, [0.5, 0.5])
    Xs = isfinite(V) ? CL.X(m, V, 298.15, [0.5, 0.5]) : nothing
    XLM = Xs === nothing ? NaN : sum(Xs[1]) / length(Xs[1])
    XCA = Xs === nothing ? NaN : sum(Xs[2]) / length(Xs[2])
    Xall = 0.5 * XLM + 0.5 * XCA
    props = [bergua_props(m, b, jb) for b in B]
    Sk = kappa_objective(props, B)
    finite_props = all(pr -> all(isfinite, pr.kT) && all(isfinite, pr.cpres), props)
    sres = finite_props ? stability(m, data) : (status = :not_tested, tpd = NaN, T = NaN, mix = "", xw = NaN, pbubble_rel = NaN)
    stab = sres.status
    rd(a, b) = 100 .* (a ./ b .- 1)
    cpres_at = [single_phase(m, P_BERGUA, T, b.x).cpres for b in B for T in T_CPRES]
    eq1, eq2 = S <= S_ref, S <= S_tol2
    ok = isempty(bnd_core) && stab == :stable && finite_props
    return (S = S, Smix = Smix, AARD = 100 * sum(abs, r) / length(r), AARDmix = AARDmix, bound_core = bnd_core, bound_all = bnd_all,
            stable = stab, stab = sres, finite_props = finite_props, eq1 = eq1, eq2 = eq2, eligible1 = ok && eq1, eligible2 = ok && eq2,
            XLM = XLM, XCA = XCA, Xall = Xall, Xclass = xclass(Xall), S_kappa = Sk,
            rdkT = [rd(pr.kT, b.kT) for (pr, b) in zip(props, B)],
            rdu = [rd(pr.u, b.u) for (pr, b) in zip(props, B)],
            rdu_cpmodel = [rd(pr.u_cpmodel, b.u) for (pr, b) in zip(props, B)],
            rdcp = [rd(pr.cp, b.Cp) for (pr, b) in zip(props, B)],
            rdalpha = [rd(pr.alpha, b.alpha) for (pr, b) in zip(props, B)],
            dcpdT = [slope(b.T, pr.cp) for (pr, b) in zip(props, B)],
            dcpdT_exp = [slope(b.T, b.Cp) for b in B],
            cpres_at = cpres_at, props = props)
end

# bubble pressure of LM:CA 1:1 at the temperatures of Dietz et al.: total and partial pressures [Pa]
function psat_point(m, Td; x = [0.5, 0.5])
    n = length(Td)
    p, pLM, pCA = fill(NaN, n), fill(NaN, n), fill(NaN, n)
    for i in 1:n
        try
            b = bubble_pressure(m, Td[i], x)
            if isfinite(b[1]) && b[1] > 0
                p[i] = b[1]
                pLM[i], pCA[i] = b[1] * b[4][1], b[1] * b[4][2]
            end
        catch
        end
    end
    return (p = p, pLM = pLM, pCA = pCA)
end
