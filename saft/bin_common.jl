# Common code of the saft folder of p03-viscosity: L-menthol (LM, species 1) + decanoic acid (capric acid, CA,
# species 2) as a binary mixture in SAFT-VR Mie (Clapeyron.jl).
#
# Model. Each species has its own segment number m, segment diameter sigma, dispersion energy epsilon, repulsive
# exponent lambda_r, association energy epsilon_HB and bonding volume K. Fixed: the molar masses, lambda_a = 6, and one
# H and one e site on each species (2B scheme, only H-e bonds). The cross interactions follow combining rules:
#   - Clapeyron's defaults for SAFT-VR Mie: sigma_12 = (sigma_1 + sigma_2)/2,
#     epsilon_12 = sqrt(epsilon_1 epsilon_2 sigma_1^3 sigma_2^3)/sigma_12^3 (no binary interaction parameter, k12 = 0),
#     lambda_12 = 3 + sqrt((lambda_1 - 3)(lambda_2 - 3));
#   - the :dufal rule for the cross-association (Clapeyron adds none by default): epsilon_HB,12 = (epsilon_HB,1 +
#     epsilon_HB,2)/2 and K_12 = ((K_1^(1/3) + K_2^(1/3))/2)^3, for the pairs H(LM)-e(CA) and e(LM)-H(CA).
#
# Parameter vector z (12 entries): LM at positions 1-6, CA at 7-12, each [m, sigma/Å, epsilon/K, lambda_r,
# epsilon_HB/K, ln(K/Å³)].
#
# Contents:
#   data        MixData, load_density, read_table, column
#   model       make_template, setparams!, model_at
#   fit         BOUNDS_LO, BOUNDS_HI, residuals_rel, residuals, objective, expand, lm_fit, lhs, start_sigma,
#               start_eps, at_bound
#   analysis    xfrac, rel_jacobian
#   properties  single_phase
# lm_fit and expand are copied from param_degen_SAFTVRMie/PE_LM1_CA1_assoc_map.jl.

using Clapeyron
using Clapeyron: ForwardDiff
using Clapeyron.LinearAlgebra
using Printf
using Random
const CL = Clapeyron

include(joinpath(@__DIR__, "tools", "read_rho_data.jl"))     # read_rho, fmtn, mixture_label

# The dev clone of Clapeyron carries the upstream fix of x0_sat_pure(model, T, crit) (src/methods/initial_guess.jl;
# commit 562095977 of Clapeyron.jl, #647, cherry-picked as d98eefdf9), which tpd and bubble_pressure need.

# -------------------------
# CONSTANTS
# -------------------------
const COMPS     = ["LM", "CA"]
# [g/mol]: C10H20O and C10H20O2 with IUPAC abridged atomic weights (156.269 and 172.268), rounded to 2 decimals as
# for the database
const MW        = [156.27, 172.27]
const LAMBDA_A  = 6.0
const COMBINING = :dufal
const ZNAMES    = ["m_LM", "sigma_LM", "epsilon_LM", "lambda_r_LM", "epsilon_HB_LM", "lnK_LM",
                   "m_CA", "sigma_CA", "epsilon_CA", "lambda_r_CA", "epsilon_HB_CA", "lnK_CA"]
const IDX_LNK   = (6, 12)                                    # entries that are already logarithms
# our densities of LM:CA 1:1 and 1:2 at 1 bar, the two mixtures of the manuscript (reports/2026-11-17-TODO-refit-LM-CA-1-1-and-1-2.md);
# the other runs of the file are not read
const RUNS      = ["LM1_CA1-1bar", "LM1_CA2-1bar"]
# bounds of the fits, per species: m, sigma [Å], epsilon [K], lambda_r, epsilon_HB [K], ln(K/Å³). epsilon_HB and K stay
# above zero (the :dufal rule gives cross-association only when both species self-associate); K as in case 2 of the
# pseudo-component work (1e-3 to 1e4 Å³)
const BOUNDS_LO = [1.0, 2.5, 50.0, 8.0, 1.0, log(1e-3)]
const BOUNDS_HI = [10.0, 8.0, 2000.0, 50.0, 6000.0, log(1e4)]
const RHO_FILE  = joinpath(@__DIR__, "..", "data", "density", "raw-rho-data.csv")   # our density (input, only read)
const U_REPEAT  = 0.05     # [kg/m³] repeatability (s.d.) of the DMA 4200 M: the second density tolerance

# -------------------------
# DATA
# -------------------------
struct MixData
    name::String           # run of raw-rho-data.csv, e.g. "LM1_CA1-1bar"
    label::String          # "LM:CA 1:1"
    x::Vector{Float64}     # mole fractions [LM, CA]
    T::Vector{Float64}     # [K]
    rho::Vector{Float64}   # [kg/m³]
    p::Float64             # [Pa]
    M::Float64             # [kg/mol], molar mass of the mixture with MW
end

# the runs `names` of raw-rho-data.csv; the mole fractions come from the molar ratio in the run title
function load_density(file = RHO_FILE, names = RUNS)
    runs = read_rho(file)
    return map(names) do nm
        r = only(filter(r -> r.name == nm, runs))
        (r.A == "LM" && r.B == "CA") || error("$nm: expected an LM:CA run")
        a, b = rationalize(r.nA), rationalize(r.nB)
        x = Float64.([a / (a + b), b / (a + b)])
        MixData(nm, mixture_label(r), x, r.T .+ 273.15, r.rho, r.P * 1e5, (x[1] * MW[1] + x[2] * MW[2]) * 1e-3)
    end
end

# a CSV file written by this folder: "#" comment lines, one header line, then comma-separated rows
function read_table(file)
    lines = filter(l -> !isempty(strip(l)) && !startswith(l, "#"), readlines(file))
    hdr = String.(split(lines[1], ","))
    rows = [String.(split(l, ",")) for l in lines[2:end]]
    return hdr, rows
end
function column(tab, name; T = Float64)
    hdr, rows = tab
    k = findfirst(==(name), hdr)
    k === nothing && error("no column $name")
    return T === String ? [r[k] for r in rows] : [parse(T, r[k]) for r in rows]
end
# the objective of the same deviation u at every point; the second density tolerance is S_repeat(data)
S_repeat(data, u = U_REPEAT) = sum(sum(abs2, u ./ d.rho) / length(d.rho) for d in data)
# names of the AARD columns of the mixtures, e.g. AARD_1_1_pct
aard_header(data) = join(["AARD_" * replace(last(split(d.label)), ":" => "_") * "_pct" for d in data], ",")

# -------------------------
# MODEL
# -------------------------
const SELF_POS  = Ref{Vector{Int}}()    # positions of the (i, i) H-e entries in the association values
const CROSS_POS = Ref{Vector{Int}}()    # positions of the (LM, CA) entries: H(LM)-e(CA) and e(LM)-H(CA)

# The template: the structure of the model (species, sites, and the two cross-association entries that the :dufal rule
# creates); its parameter values are placeholders, replaced by setparams!. implicit_ad: the derivatives of the
# association fractions come from the implicit function theorem.
function make_template()
    pair(c) = ((c, "H"), (c, "e"))
    m = SAFTVRMie(COMPS; userlocations = (;
            Mw = MW, segment = [3.0, 3.0], sigma = [4.5, 4.4], epsilon = [300.0, 310.0],
            lambda_r = [15.0, 16.0], lambda_a = [LAMBDA_A, LAMBDA_A], n_H = [1, 1], n_e = [1, 1],
            epsilon_assoc = Dict(pair(c) => 2000.0 for c in COMPS),
            bondvol = Dict(pair(c) => 100e-30 for c in COMPS)),
        assoc_options = AssocOptions(combining = COMBINING, implicit_ad = true))
    A, B = m.params.epsilon_assoc.values, m.params.bondvol.values
    A.indices == B.indices || error("epsilon_assoc and bondvol differ in layout")
    self, cross = zeros(Int, length(COMPS)), Int[]
    for (idx, (i, j), (a, b)) in CL.indices(A)
        if i == j
            self[i] == 0 || error("species $i has more than one self-association pair")
            self[i] = idx
        else
            push!(cross, idx)
        end
    end
    (all(>(0), self) && length(cross) == 2) || error("expected one self pair per species and two cross pairs")
    SELF_POS[], CROSS_POS[] = self, cross
    return m
end

# Sets the parameters z of both species and the cross terms, with the combining rules written out (see the header).
# Every entry is written in place, so the layout of the parameters never changes: the copies made by
# Clapeyron.promote_model share the index arrays of the association parameters with the template, and
# Clapeyron.recombine! may add or drop association entries (and rebuilds the shared site list), so it is not used.
function setparams!(m, z)
    p = m.params
    s, c = SELF_POS[], CROSS_POS[]
    σ = (z[2] * 1e-10, z[8] * 1e-10)
    ε = (z[3], z[9])
    λ = (z[4], z[10])
    εhb = (z[5], z[11])
    K = (exp(z[6]) * 1e-30, exp(z[12]) * 1e-30)
    for i in 1:2
        p.segment.values[i] = z[6(i-1)+1]
        p.sigma.values[i, i] = σ[i]
        p.epsilon.values[i, i] = ε[i]
        p.lambda_r.values[i, i] = λ[i]
        p.epsilon_assoc.values.values[s[i]] = εhb[i]
        p.bondvol.values.values[s[i]] = K[i]
    end
    σ12 = (σ[1] + σ[2]) / 2
    ε12 = sqrt(ε[1] * ε[2] * σ[1]^3 * σ[2]^3) / σ12^3
    λ12 = 3 + sqrt((λ[1] - 3) * (λ[2] - 3))
    for (i, j) in ((1, 2), (2, 1))
        p.sigma.values[i, j] = σ12
        p.epsilon.values[i, j] = ε12
        p.lambda_r.values[i, j] = λ12
    end
    εhb12 = (εhb[1] + εhb[2]) / 2
    K12 = ((cbrt(K[1]) + cbrt(K[2])) / 2)^3
    for k in c
        p.epsilon_assoc.values.values[k] = εhb12
        p.bondvol.values.values[k] = K12
    end
    return m
end
# a copy of the template with the parameters z, of the number type of z (ForwardDiff duals in the Jacobians)
model_at(tmpl, z) = setparams!(CL.promote_model(eltype(z), tmpl), z)

# -------------------------
# FIT
# -------------------------
# liquid volume, or NaN when the solver fails
function vliq(m, p, T, x)
    try
        return volume(m, p, T, x; phase = :liquid, threaded = false)
    catch
        return NaN
    end
end

# relative deviations ρ_model/ρ_exp - 1 at every point of every mixture, liquid root at the measured T and p
function residuals_rel(tmpl, z, data)
    m = model_at(tmpl, z)
    r = Vector{eltype(z)}(undef, sum(d -> length(d.T), data))
    k = 0
    for d in data, i in eachindex(d.T)
        k += 1
        v = vliq(m, d.p, d.T[i], d.x)
        r[k] = d.M / v / d.rho[i] - 1
    end
    return r
end
# weighted so that S = sum(r²) is the sum over the mixtures of the mean squared relative deviation (Clapeyron's
# default objective with one data file per mixture): each mixture weighs the same
function residuals(tmpl, z, data)
    r = residuals_rel(tmpl, z, data)
    k = 0
    for d in data
        w = 1 / sqrt(length(d.T))
        for _ in d.T
            k += 1
            r[k] *= w
        end
    end
    return r
end
objective(r) = (S = sum(abs2, r); isfinite(S) ? S : Inf)

function expand(z, free, x)
    zz = Vector{eltype(x)}(undef, length(z))
    for k in eachindex(z)
        zz[k] = z[k]
    end
    for (j, k) in enumerate(free)
        zz[k] = x[j]
    end
    return zz
end

# Levenberg-Marquardt with Marquardt's scaling and box bounds: a variable at a bound whose gradient points out of the
# box is held there for the step, and trial points are projected on the box. The variables not in `free` stay at their
# values in z0. Converged when an accepted step lowers S by less than 1e-12 (relative), or the step or the projected
# gradient is negligible, or no damped step lowers S. Added here: a fit also stops,
# with status :stalled, when S fell by less than
# stall_tol (relative) over the last stall_its iterations. Returns (z, S, iterations, status). If `trace` is a vector,
# the objective at the start and after each iteration is appended to it (entry k + 1 after iteration k).
function lm_fit(f, z0, lo, hi, free; maxit = 300, stall_its = 25, stall_tol = 1e-6, trace = nothing)
    x = z0[free]
    xl, xh = lo[free], hi[free]
    F(x) = f(expand(z0, free, x))
    r = F(x)
    S = objective(r)
    isfinite(S) || return (z0, Inf, 0, :infeasible)
    λ = 1e-3
    status = :maxit
    it = 0
    hist = Float64[S]
    while it < maxit
        if length(hist) > stall_its && (hist[end-stall_its] - hist[end]) < stall_tol * hist[end]
            status = :stalled
            break
        end
        it += 1
        J = ForwardDiff.jacobian(F, x)
        if !all(isfinite, J)
            status = :nan_jacobian
            break
        end
        A = J' * J
        g = J' * r
        d = max.(diag(A), 1e-12 * maximum(diag(A)))
        atlo = x .<= xl .+ 1e-12 .* max.(1.0, abs.(xl))
        athi = x .>= xh .- 1e-12 .* max.(1.0, abs.(xh))
        fr = findall(.!((atlo .& (g .> 0)) .| (athi .& (g .< 0))))
        if isempty(fr) || maximum(abs.(g[fr] .* max.(abs.(x[fr]), 1.0))) / S < 1e-10
            status = :converged
            break
        end
        accepted = false
        while λ < 1e12
            δ = zeros(length(x))
            δ[fr] = -((A[fr, fr] + λ * Diagonal(d[fr])) \ g[fr])
            xn = clamp.(x .+ δ, xl, xh)
            rn = F(xn)
            Sn = objective(rn)
            if Sn < S
                dS = (S - Sn) / S
                step = maximum(abs.(xn .- x) ./ max.(abs.(x), 1.0))
                x, r, S = xn, rn, Sn
                push!(hist, S)
                λ = max(λ / 5, 1e-12)
                accepted = true
                if dS < 1e-12 || step < 1e-11
                    status = :converged
                end
                break
            end
            λ *= 8
        end
        if !accepted
            status = :converged     # no damped step lowers S: a minimum to the precision of the residuals
            break
        end
        status == :converged && break
    end
    trace === nothing || append!(trace, hist)
    return (expand(z0, free, x), S, it, status)
end

# Latin hypercube: n points in [0, 1]^d, one in each of the n strata of every coordinate
function lhs(rng, n, d)
    U = Matrix{Float64}(undef, n, d)
    for j in 1:d
        U[:, j] = (randperm(rng, n) .- rand(rng, n)) ./ n
    end
    return U
end
# starts of sigma and epsilon of species i for its m and lambda_r: the molecular volume m sigma³ and the attraction of
# the LM:CA 1:1 pseudo-component without association, scaled
# by the molar mass and, for epsilon, by m and by the van der Waals constant of the Mie potential (lambda_a = 6);
# f scales the starting epsilon
alpha_vdw(lr) = (lr / (lr - 6)) * (lr / 6)^(6 / (lr - 6)) * (1 / 3 - 1 / (lr - 3))
start_sigma(m, i) = 4.46 * cbrt(3 * (MW[i] / 164.27) / m)
start_eps(m, lr, f) = clamp(f * 343 * (3 / m)^0.4 * alpha_vdw(12.0) / alpha_vdw(lr), 60.0, 1900.0)

# names of the parameters among `free` that sit at a bound (within 1e-6 of the range)
function at_bound(z, lo, hi, free)
    names = String[]
    for q in free
        tol = 1e-6 * (hi[q] - lo[q])
        (z[q] <= lo[q] + tol || z[q] >= hi[q] - tol) && push!(names, ZNAMES[q])
    end
    return join(names, "+")
end

# -------------------------
# ANALYSIS
# -------------------------
# nonbonded fractions in the liquid at p, T, x: (X of LM, X of CA, X of all sites), each the mean over the species'
# H and e sites; X of all sites = x_LM X_LM + x_CA X_CA, since both species carry two sites
function xfrac(tmpl, z; T = 298.15, p = 1e5, x = [0.5, 0.5])
    m = model_at(tmpl, z)
    V = vliq(m, p, T, x)
    isfinite(V) || return (NaN, NaN, NaN)
    Xs = CL.X(m, V, T, x)
    XLM, XCA = sum(Xs[1]) / length(Xs[1]), sum(Xs[2]) / length(Xs[2])
    return (XLM, XCA, x[1] * XLM + x[2] * XCA)
end

# Jacobian of the relative deviations ρ_model/ρ_exp - 1 (not weighted) with respect to the logarithms of the
# parameters in `free` (the entries ln K already are logarithms): the change of the deviations for a relative change
# of each parameter
function rel_jacobian(tmpl, z, data, free = collect(1:length(z)))
    J = ForwardDiff.jacobian(x -> residuals_rel(tmpl, expand(z, free, x), data), z[free])
    sc = [k in IDX_LNK ? 1.0 : z[k] for k in free]
    return J .* sc'
end

# -------------------------
# PROPERTIES
# -------------------------
# ideal-gas heat capacity of each species by the Joback group contribution (Clapeyron's JobackIdeal), in the order of
# COMPS; the groups are those of reports/_source/saft_bergua_check.jl
joback_ideal() = JobackIdeal([("menthol", ["-CH3" => 3, ">CH-" => 1, "ring-CH2-" => 3, "ring>CH-" => 3, "-OH (alcohol)" => 1]),
                              ("decanoic acid", ["-CH3" => 1, "-CH2-" => 8, "-COOH (acid)" => 1])])

# single-phase properties of the liquid at p, T, x: mass density [kg/m³], isothermal compressibility [1/Pa], isobaric
# expansivity [1/K] and residual isobaric heat capacity C_p - C_p^ig [J/mol/K]
function single_phase(m, p, T, x)
    V = vliq(m, p, T, x)
    isfinite(V) || return (rho = NaN, kappaT = NaN, alpha = NaN, cpres = NaN)
    return (rho = CL.VT_mass_density(m, V, T, x), kappaT = CL.VT_isothermal_compressibility(m, V, T, x),
            alpha = CL.VT_isobaric_expansivity(m, V, T, x),
            cpres = CL.VT_isobaric_heat_capacity(m, V, T, x) - CL.VT_isobaric_heat_capacity(m.idealmodel, V, T, x))
end
