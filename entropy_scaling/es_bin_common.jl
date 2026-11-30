# Common code of param_EntropyScaling_v2: the viscosity data, the binary SAFT-VR Mie candidates of L-menthol (LM) +
# decanoic acid (CA), the entropy scaling framework of EntropyScaling.jl (ESFramework, version 0.4.1) for the binary,
# and the liquid properties used to explain the results. Included by the scripts of this folder.
#
# Sources of copied code:
#   read_runs                         param_degen_EntropyScaling/es_common.jl (adapted from rho_v1/read_rho_data.jl)
#   y0min_package, y0min_bounded      param_degen_EntropyScaling/es_common.jl, here for one species of the binary
#   vliq, lnphi_liquid, stability     param_degen_SAFTVRMie_binary/bin_common.jl and bin_eval.jl
#   joback_ideal, read_table, column  param_degen_SAFTVRMie_binary/bin_common.jl
# The binary fit repeats the steps of the fitting constructor of ESFramework (EntropyScaling 0.4.1,
# src/models/framework.jl, lines 151-205), which accepts one component only, with the package's own functions for a
# mixture (scaling_variable, scaling, scaling_model). The package is called unchanged.

using Clapeyron
using Clapeyron: ForwardDiff
using Clapeyron.LinearAlgebra
using EntropyScaling
using Printf
using Random
using Statistics

const ES = EntropyScaling
const CL = Clapeyron
const Optim = ES.Optim
const LsqFit = ES.LsqFit

const CANDIDATES = ["B", "D", "E", "A2"]
const MIXTURES = ["1:1", "1:2"]                     # the two mixtures of the manuscript (reports/2026-11-17-TODO-refit-LM-CA-1-1-and-1-2.md)
const RGAS = ES.R                                  # J/(mol K), the value of the package
const G_VISC = (-1.6386, 1.3923)                   # g1, g2 of the viscosity correlation (framework.jl, scaling_model)
const TSTAR_LO, TSTAR_HI = 0.3, 400.0              # range of the Kim-Monroe collision integral, T* = T/eps_CE
const ALPHA_NAMES = ("alpha_ln", "alpha_1", "alpha_2", "alpha_3")

# -------------------------
# DATA
# -------------------------
# Layout of CSV/raw-visc-data.csv: the header "Temperature (°C),Viscosity (mPa·s)", then one block per run: a title row
# "<A><nA>_<B><nB>-<P>bar," (e.g. "LM1_CA2-1bar,"), one row per point, a "," row between blocks.
function read_runs(file, quantity)
    rows = [strip.(split(rstrip(l, '\r'), ',')) for l in readlines(file)]
    hdr  = [lstrip(c, '﻿') for c in rows[1]]
    length(hdr) >= 2 && startswith(hdr[1], "Temperature") && occursin("°C", hdr[1]) && startswith(hdr[2], quantity) ||
        error("$(basename(file)): expected the header 'Temperature (°C),$quantity (...)'")
    runs = []
    run  = nothing
    for i in 2:length(rows)
        a = rows[i][1]; b = length(rows[i]) >= 2 ? rows[i][2] : ""
        isempty(a) && isempty(b) && continue                          # separator row
        m = match(r"^([A-Za-z]+)([\d.]+)_([A-Za-z]+)([\d.]+)-([\d.]+)bar$", a)
        if m !== nothing && isempty(b)                                # title row: a new run starts
            run = (name = String(a), P = parse(Float64, m[5]), T = Float64[], y = Float64[])
            push!(runs, run)
        else                                                          # data row
            t, v = tryparse(Float64, a), tryparse(Float64, b)
            (run === nothing || t === nothing || v === nothing) &&
                error("$(basename(file)), line $i: cannot read '$a' | '$b' as a run title or as two numbers")
            push!(run.T, t); push!(run.y, v)
        end
    end
    isempty(runs) && error("$(basename(file)): no runs found")
    for r in runs
        length(r.T) >= 2 || error("$(r.name): fewer than 2 points")
        issorted(r.T) && allunique(r.T) || error("$(r.name): temperatures must rise from row to row")
    end
    allunique(r.name for r in runs) || error("$(basename(file)): a run name appears twice")
    return runs
end

struct ViscRun
    name::String           # run name of the workbook, e.g. LM1_CA2-50bar
    label::String          # mixture, e.g. 1:2
    x::Vector{Float64}     # mole fractions [x_LM, x_CA]
    p::Float64             # [Pa]
    T::Vector{Float64}     # [K]
    eta::Vector{Float64}   # [Pa s]
end

numlabel(v) = (s = string(v); endswith(s, ".0") ? s[1:end-2] : s)

# all runs of the file; the composition comes from the run name (checked against the workbook by tools/extract_visc.jl)
function load_visc(file = joinpath(@__DIR__, "CSV", "raw-visc-data.csv"))
    runs = map(read_runs(file, "Viscosity")) do r
        m = match(r"^LM([\d.]+)_CA([\d.]+)-([\d.]+)bar$", r.name)
        m === nothing && error("$(r.name): not an LM:CA run")
        a, b = parse(Float64, m[1]), parse(Float64, m[2])
        x = a / (a + b)
        ViscRun(r.name, numlabel(a) * ":" * numlabel(b), [x, 1 - x], r.P * 1e5, r.T .+ 273.15, r.y .* 1e-3)
    end
    sort(unique(r.label for r in runs)) == sort(MIXTURES) || error("the runs must be those of the mixtures $(MIXTURES)")
    return runs
end
run_of(runs, label, p_bar) = only(filter(r -> r.label == label && r.p == p_bar * 1e5, runs))

# simple CSV tables with '#' comment lines (param_degen_SAFTVRMie_binary/bin_common.jl)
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

fmtcell(x::AbstractFloat) = isfinite(x) ? @sprintf("%.10g", x) : "NaN"
fmtcell(x::Bool) = x ? "true" : "false"
fmtcell(x) = string(x)
# rows: vectors of Dicts (missing keys: empty cells); header comment lines first
function write_rows(file, rows, cols; comments = String[])
    mkpath(dirname(file))
    open(file, "w") do io
        for c in comments
            println(io, "# ", c)
        end
        println(io, join(cols, ","))
        for r in rows
            println(io, join([haskey(r, c) ? fmtcell(r[c]) : "" for c in cols], ","))
        end
    end
end

# -------------------------
# GROUPS (PARAMETER SETS)
# -------------------------
# The groups of p03-viscosity: group 0, the best of the 64 fits without association (epsilon_HB = 0), whose
# density objective is the density tolerance; and A, A2, B, C2, D, E, the representatives of the classes of X (suffix 2:
# second density tolerance). Their parameters are those of CSV/parameter_sets.csv, imported from
# ../saft/CSV/parameter_sets.csv with its checksum by tools/import_parameter_sets.jl, where every criterion of the
# framework is evaluated for each group. The CSV files of this folder keep the column name "candidate" for the group.
const GROUPS = ["0", "A", "A2", "B", "C2", "D", "E"]
const CANDIDATES = GROUPS
const PARAM_FILE = joinpath(@__DIR__, "CSV", "parameter_sets.csv")

# The model of the saft folder (copied from ../saft/bin_common.jl): L-menthol (LM, species 1) + decanoic acid (CA,
# species 2), each with m, sigma, epsilon, lambda_r, epsilon_HB and K; fixed molar masses, lambda_a = 6 and one H and
# one e site per species. Cross interactions: Clapeyron's combining rules for sigma, epsilon (k12 = 0) and lambda_r, and
# the :dufal rule for the cross-association, epsilon_HB,12 = (epsilon_HB,1 + epsilon_HB,2)/2 and
# K_12 = ((K_1^(1/3) + K_2^(1/3))/2)^3. Parameter vector z: [m, sigma/Å, epsilon/K, lambda_r, epsilon_HB/K, ln(K/Å³)] of
# LM, then of CA.
const COMPS     = ["LM", "CA"]
const MW        = [156.27, 172.27]
const LAMBDA_A  = 6.0
const COMBINING = :dufal
const ZNAMES    = ["m_LM", "sigma_LM", "epsilon_LM", "lambda_r_LM", "epsilon_HB_LM", "lnK_LM",
                   "m_CA", "sigma_CA", "epsilon_CA", "lambda_r_CA", "epsilon_HB_CA", "lnK_CA"]
const PARAM_NAMES = ("m", "sigma_A", "epsilon_K", "lambda_r", "epsilon_HB_K", "K_A3")
const SELF_POS  = Ref{Vector{Int}}()    # positions of the (i, i) H-e entries in the association values
const CROSS_POS = Ref{Vector{Int}}()    # positions of the (LM, CA) entries: H(LM)-e(CA) and e(LM)-H(CA)

# The template: the structure of the model; its values are placeholders, replaced by setparams!. implicit_ad = true: the
# derivatives of the association fractions come from the implicit function theorem (for second derivatives in T and V).
function make_template(; implicit_ad = true)
    pair(c) = ((c, "H"), (c, "e"))
    m = SAFTVRMie(COMPS; userlocations = (;
            Mw = MW, segment = [3.0, 3.0], sigma = [4.5, 4.4], epsilon = [300.0, 310.0],
            lambda_r = [15.0, 16.0], lambda_a = [LAMBDA_A, LAMBDA_A], n_H = [1, 1], n_e = [1, 1],
            epsilon_assoc = Dict(pair(c) => 2000.0 for c in COMPS),
            bondvol = Dict(pair(c) => 100e-30 for c in COMPS)),
        assoc_options = AssocOptions(combining = COMBINING, implicit_ad = implicit_ad))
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

# Sets the parameters z of both species and the cross terms in place (the layout never changes; Clapeyron.recombine! is
# not used, because the copies share the index arrays of the association parameters with the template).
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
# a copy of the template with the parameters z
model_at(tmpl, z) = setparams!(CL.promote_model(eltype(z), tmpl), z)

# the groups of CSV/parameter_sets.csv: parameters z and the columns of the criteria, by group name
function read_groups(file = PARAM_FILE)
    hdr, rows = read_table(file)
    col(r, n) = r[findfirst(==(n), hdr)]
    return Dict(col(r, "group") => (z = [parse(Float64, col(r, n)) for n in ZNAMES],
                                    meets = col(r, "meets_all_criteria") == "true", eligible = col(r, "eligible") == "true",
                                    stored = col(r, "stored") == "true", failed = col(r, "criteria_failed")) for r in rows)
end
const GROUP_TABLE = Ref{Any}(nothing)
group_info(n) = (GROUP_TABLE[] === nothing && (GROUP_TABLE[] = read_groups()); GROUP_TABLE[][n])
const TEMPLATES = Dict{Bool,Any}()
template(iad) = get!(() -> make_template(; implicit_ad = iad), TEMPLATES, iad)
# the model of a group; load_candidate_iad: with the implicit-function derivatives of the association solver
load_candidate(n) = model_at(template(false), group_info(n).z)
load_candidate_iad(n) = model_at(template(true), group_info(n).z)
# species label of the CSV files: LM_<group>, CA_<group>
species_label(n, i) = COMPS[i] * "_" * n

# parameters of species i (1 = LM, 2 = CA) as in TABLE_SETS, and the cross-association entries H(LM)-e(CA), e(LM)-H(CA)
function species_params(m, i)
    p = m.params
    return [p.segment.values[i], p.sigma.values[i, i] * 1e10, p.epsilon.values[i, i], p.lambda_r.values[i, i],
            p.epsilon_assoc[i, i][1, 2], p.bondvol[i, i][1, 2] * 1e30]
end
cross_assoc(m) = (eps = (m.params.epsilon_assoc[1, 2][1, 2], m.params.epsilon_assoc[1, 2][2, 1]),
                  K = (m.params.bondvol[1, 2][1, 2] * 1e30, m.params.bondvol[1, 2][2, 1] * 1e30))

# -------------------------
# LIQUID PROPERTIES
# -------------------------
function vliq(m, p, T, x)
    try
        return volume(m, p, T, x; phase = :liquid, threaded = false)
    catch
        return NaN
    end
end

# residual entropy at (V, T) [J/(mol K)], molar for normalized x: s_res = s(T, V) - s_ig(T, V)
sres(m, V, T, x) = CL.VT_entropy_res(m, V, T, x)

# properties of the liquid at p, T, x: molar volume [m³/mol], mass density [kg/m³], residual entropy [J/(mol K)],
# residual isobaric heat capacity c_p - c_p,ig [J/(mol K)], isobaric expansivity [1/K], isothermal compressibility
# [1/Pa], and the fraction of nonbonded sites of LM, of CA and of all sites
function liquid_props(m, p, T, x)
    V = vliq(m, p, T, x)
    isfinite(V) || return nothing
    Xs = CL.X(m, V, T, x)
    XLM, XCA = mean(Xs[1]), mean(Xs[2])
    nLM, nCA = length(Xs[1]), length(Xs[2])
    return (V = V, rho = CL.VT_mass_density(m, V, T, x), s = sres(m, V, T, x),
            cpres = CL.VT_isobaric_heat_capacity(m, V, T, x) - CL.VT_isobaric_heat_capacity(m.idealmodel, V, T, x),
            cvres = CL.VT_isochoric_heat_capacity(m, V, T, x) - CL.VT_isochoric_heat_capacity(m.idealmodel, V, T, x),
            alpha = CL.VT_isobaric_expansivity(m, V, T, x), kappaT = CL.VT_isothermal_compressibility(m, V, T, x),
            XLM = XLM, XCA = XCA, Xall = (x[1] * nLM * XLM + x[2] * nCA * XCA) / (x[1] * nLM + x[2] * nCA))
end

# ideal-gas heat capacity of each species by the Joback group contribution (Clapeyron's JobackIdeal), LM first; groups
# as in param_degen_SAFTVRMie_binary/bin_common.jl
joback_ideal() = JobackIdeal([("menthol", ["-CH3" => 3, ">CH-" => 1, "ring-CH2-" => 3, "ring>CH-" => 3, "-OH (alcohol)" => 1]),
                              ("decanoic acid", ["-CH3" => 1, "-CH2-" => 8, "-COOH (acid)" => 1])])

# -------------------------
# STABILITY OF THE LIQUID (param_degen_SAFTVRMie_binary/bin_eval.jl)
# -------------------------
# Second liquid: tpd(w) = sum_i w_i (ln w_i + ln phi_i(w) - ln z_i - ln phi_i(z)), both liquid roots, at the trial
# compositions w of X_GRID; unstable when the lowest tpd is below TPD_TOL. Vapor: the liquid boils when
# sum_i z_i phi_i(z) > 1 (bubble pressure above the pressure).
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
function stability(m, runs; grid = X_GRID)
    worst = (tpd = Inf, T = NaN, mix = "", p = NaN, xw = NaN)
    pb = 0.0
    for (p, T) in unique([(d.p, T) for d in runs for T in d.T])
        lw = [lnphi_liquid(m, p, T, [xw, 1 - xw]) for xw in grid]
        for d in runs
            (d.p == p && T in d.T) || continue
            lz = lnphi_liquid(m, p, T, d.x)
            all(isfinite, lz) || return merge((status = :failed,), worst, (pbubble_rel = NaN,))
            dz = log.(d.x) .+ lz
            pb = max(pb, sum(d.x .* exp.(lz)))
            for (k, xw) in enumerate(grid)
                all(isfinite, lw[k]) || continue
                w = [xw, 1 - xw]
                t = sum(w .* (log.(w) .+ lw[k] .- dz))
                t < worst.tpd && (worst = (tpd = t, T = T, mix = d.label, p = p, xw = xw))
            end
        end
    end
    status = worst.tpd < TPD_TOL ? :unstable_liquid : pb > 1 ? :unstable_vapour : :stable
    return merge((status = status,), worst, (pbubble_rel = pb,))
end

# -------------------------
# ZERO-DENSITY REFERENCE OF ONE SPECIES (EntropyScaling 0.4.1, framework.jl: init_framework_params)
# -------------------------
# 1. Tc, pc = crit_pure of the species; sigma_CE, eps_CE from the corresponding-states principle with the Lennard-Jones
#    critical constants; a Chapman-Enskog model with these and Mw.
# 2. Y0+min = minimum over T of the scaled zero-density viscosity
#       Y0+(T) = 5/(16 sqrt(pi)) (B + T dB/dT)^(2/3) / (sigma_CE² Omega22(T/eps_CE))     (B per molecule)
#    The package finds it with Optim's LBFGS started at T = 2 Tc, without bounds.
y0plus(ce, eos, T) = ES.property_CE_plus(Viscosity(), ce, eos, T; i = 1)
dTB(eos, T) = CL.second_virial_coefficient(eos, T) + T * ES.second_virial_coefficient_dT(eos, T)   # [m³/mol]

function ce_species(pe)
    Tc, pc, vc = crit_pure(pe)
    σCE, εCE = ES.correspondence_principle(Tc, pc)
    ce = ES.ChapmanEnskog(pe.components; userlocations = (; sigma = [σCE], epsilon = [εCE], Mw = CL.mw(pe)))
    return (ce = ce, Tc = Tc, pc = pc, sigma = σCE, eps = εCE)
end

# step 2 as in the package, recording the temperatures the search evaluates; status :ok, :negative_T (the search
# reached T < 0), :dTB_negative (it reached B + T dB/dT < 0) or :other
function y0min_package(ce, eos, Tc)
    visited = Float64[]
    optf(x) = (push!(visited, ForwardDiff.value(x[1])); y0plus(ce, eos, x[1]))
    try
        sol = Optim.optimize(optf, [2 * Tc], Optim.LBFGS(), Optim.Options(f_reltol = 1e-8); autodiff = ES.AutoForwardDiff())
        return (Y0min = Optim.minimum(sol), Tmin = Optim.minimizer(sol)[1], status = :ok,
                Tlo = minimum(visited), Thi = maximum(visited), n = length(visited))
    catch e
        st = !isempty(visited) && minimum(visited) < 0 ? :negative_T :
             (e isa DomainError && occursin("xponentiation", sprint(showerror, e))) ? :dTB_negative : :other
        return (Y0min = NaN, Tmin = NaN, status = st, Tlo = isempty(visited) ? NaN : minimum(visited),
                Thi = isempty(visited) ? NaN : maximum(visited), n = length(visited))
    end
end

# step 2 with bounds: Y0+(T) on a logarithmic grid of T* from 0.3 to 400; valid where B + T dB/dT > 0 and Y0+ is
# finite; the contiguous valid run around Tc; its first interior local minimum refined by Brent's method. Status
# :interior, or :none when the run has no interior minimum.
function y0min_bounded(ce, eos, εCE; npts = 300)
    Ts = εCE .* 10 .^ range(log10(TSTAR_LO), log10(TSTAR_HI), length = npts)
    ys = fill(NaN, npts)
    for (k, T) in enumerate(Ts)
        d = try dTB(eos, T) catch; NaN end
        y = try y0plus(ce, eos, T) catch; NaN end
        isfinite(d) && d > 0 && isfinite(y) && (ys[k] = y)
    end
    valid = isfinite.(ys)
    kc = argmin(abs.(log.(Ts ./ (1.321 * εCE))))
    valid[kc] || return (Y0min = NaN, Tmin = NaN, status = :none, Tlo = NaN, Tend = NaN, Ts = Ts, ys = ys)
    a, b = kc, kc
    while a > 1 && valid[a-1]
        a -= 1
    end
    while b < npts && valid[b+1]
        b += 1
    end
    Tlo, Tend = Ts[a], b < npts ? Ts[b+1] : Ts[end]     # lowest valid T; first invalid T above the run (or the end)
    k = findfirst(i -> ys[i] <= ys[i-1] && ys[i] <= ys[i+1], a+1:b-1)
    k === nothing && return (Y0min = NaN, Tmin = NaN, status = :none, Tlo = Tlo, Tend = Tend, Ts = Ts, ys = ys)
    i = a + k
    sol = Optim.optimize(T -> y0plus(ce, eos, T), Ts[i-1], Ts[i+1], Optim.Brent(); rel_tol = 1e-10)
    return (Y0min = Optim.minimum(sol), Tmin = Optim.minimizer(sol), status = :interior, Tlo = Tlo, Tend = Tend,
            Ts = Ts, ys = ys)
end

# zero-density reference of both species of a candidate, read back from CSV/zero_density.csv (written by
# ES_inputs.jl): sigma_CE [Å], eps_CE [K] and the Y0+min used (the fallback where the framework has none)
struct ZeroDensity
    sigma::Vector{Float64}
    eps::Vector{Float64}
    Y0min::Vector{Float64}
    fallback::Vector{Bool}
end
function load_zero_density(n; file = joinpath(@__DIR__, "CSV", "zero_density.csv"))
    tab = read_table(file)
    cand, sp = column(tab, "candidate"; T = String), column(tab, "species"; T = String)
    k = [findfirst(i -> cand[i] == n && sp[i] == s, eachindex(cand)) for s in (species_label(n, 1), species_label(n, 2))]
    any(isnothing, k) && error("zero_density.csv: no rows for candidate $n")
    return ZeroDensity(column(tab, "sigma_CE_A")[k], column(tab, "eps_CE_K")[k], column(tab, "Y0min_used")[k],
                       column(tab, "fallback"; T = String)[k] .== "true")
end

# -------------------------
# ENTROPY SCALING FRAMEWORK FOR THE BINARY (EntropyScaling 0.4.1)
# -------------------------
# The package's equations for a mixture with mole fractions x (framework.jl, chapman_enskog.jl, scalings.jl):
#   s^s   = -s_res / (R sum_i x_i m_i)                                 (scaling_variable; m_i the segment numbers)
#   eta^s = (W/Y0+ + (1 - W)/Y0+min) eta+,   eta+ = eta (-s_res/R)^(2/3) / (rho_N^(2/3) sqrt(M k T / N_A))
#           with W = 1/(1 + exp(20 (s^s - 0.5))), Y0+ and Y0+min of the species mixed by Wilke's rule   (scaling)
#   ln eta^s = sum_i x_i (alpha_ln,i ln(1+s^s) + alpha_1,i s^s + alpha_2,i s^s² + alpha_3,i s^s³) / (1 + g1 ln(1+s^s) + g2 s^s)
# The alphas are ordered alpha_ln, alpha_1, alpha_2, alpha_3 of LM, then the same of CA (alpha_0 = 0, as the package).
function es_param(eos, zd::ZeroDensity; alphas = zeros(8))
    comps = eos.components
    ce = ES.ChapmanEnskog(comps; userlocations = (; sigma = copy(zd.sigma), epsilon = copy(zd.eps), Mw = CL.mw(eos)))
    α0, α1, α2, α3, αln = ES.get_α0(Viscosity(), comps)
    Y0p = CL.SingleParam("minimum(Y₀⁺)", comps, copy(zd.Y0min))
    param = ES.ESFrameworkParam(α0, α1, α2, α3, αln, eos.params.segment, Y0p, ce, Viscosity())
    return set_alphas!(param, alphas)
end
function set_alphas!(param, a)
    param.αln.values .= [a[1], a[5]]
    param.α1.values .= [a[2], a[6]]
    param.α2.values .= [a[3], a[7]]
    param.α3.values .= [a[4], a[8]]
    return param
end
get_alphas(param) = [param.αln.values[1], param.α1.values[1], param.α2.values[1], param.α3.values[1],
                     param.αln.values[2], param.α1.values[2], param.α2.values[2], param.α3.values[2]]
# the package's model: viscosity(model, p, T, x; phase = :liquid) evaluates it
es_model(eos, param) = ES.ESFramework(eos.components, ES.ESFrameworkParam[param], eos, ES.REF_FRAMEWORK)

# scaled point: the EoS liquid volume at (p, T, x), s_res, s^s, ln eta^s of the measured viscosity
function scaled_point(param, eos, p, T, x, eta)
    V = vliq(eos, p, T, x)
    s = sres(eos, V, T, x)
    ss = ES.scaling_variable(param, s, x)
    Ys = ES.scaling(param, eos, eta, T, 1 / V, s, x)
    return (V = V, s = s, ss = ss, lnYs = log(Ys))
end

# the correlation: basis functions of one species, divided by the denominator
es_basis(s) = (d = 1 + G_VISC[1] * log1p(s) + G_VISC[2] * s; (log1p(s) / d, s / d, s^2 / d, s^3 / d))
# ln eta^s of a mixture x at s^s, alphas a (8)
lneta_s(a, s, x) = sum(x[1] * a[k] * es_basis(s)[k] + x[2] * a[4+k] * es_basis(s)[k] for k in 1:4)
# design row of one point: the columns of the eight alphas
design_row(s, x) = (b = es_basis(s); [x[1] * b[1], x[1] * b[2], x[1] * b[3], x[1] * b[4], x[2] * b[1], x[2] * b[2], x[2] * b[3], x[2] * b[4]])

# predicted viscosity [Pa s] at the scaled point P of a mixture x, through the package's inverse scaling
eta_from_point(param, eos, T, x, P, lnYs_model) = ES.scaling(param, eos, exp(lnYs_model), T, 1 / P.V, P.s, x; inverse = true)

# least-squares fit of the alphas with index set `free` (the others zero): the correlation is linear in the alphas, so
# the least-squares solution of the package's objective, sum (ln eta^s_model - ln eta^s_data)², is unique when the
# design matrix has full column rank; solved by QR. Returns the eight alphas, the singular values of the design
# matrix of the free columns and the residuals.
function fit_alphas(A, y; free = 1:8)
    Af = A[:, free]
    af = Af \ y
    a = zeros(8)
    a[free] = af
    return (alphas = a, sv = svdvals(Af), res = A * a .- y)
end
