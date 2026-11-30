# model_density.jl: liquid density of LM:CA 1:1 and 1:2 from the SAFT-VR Mie parameter sets, for the density figure.
#
# The sets (SETS of common.jl) are built from data/parameter_sets.csv, the parameter table of the saft folder from
# which the entropy-scaling folder also builds its models (since task 9 of the manuscript, 25 November 2026; until then
# from the database rows LM_bin2_<X> and CA_bin2_<X> of the development copy of Clapeyron, which are not committed).
# The density is that of the liquid root at the given T and p. Writes
#   data/saft_density_curves.csv  every set and mixture at 0.1 MPa, 288.15-348.15 K in steps of 0.5 K;
#   data/saft_density_points.csv  every set at the measured points and at the literature points (290-345 K).
# Checks: the 12 parameters of the table equal those of candidates.csv; the volumes at the 36 viscosity points equal
# eos_points.csv; the deviations from the measured density reproduce the AARD of candidates.csv.
#
# Run from figures/:  julia --project=../../entropy_scaling/julia_env scripts/model_density.jl

include(joinpath(@__DIR__, "common.jl"))
using Clapeyron

# The model of the saft folder, as in entropy_scaling/es_bin_common.jl (make_template and setparams! copied from it):
# L-menthol (LM, species 1) + capric acid (CA, species 2), each with m, sigma, epsilon, lambda_r, epsilon_HB and K;
# fixed molar masses, lambda_a = 6 and one H and one e site per species. Cross interactions: Clapeyron's combining
# rules for sigma, epsilon (k12 = 0) and lambda_r, and the :dufal rule for the cross-association,
# epsilon_HB,12 = (epsilon_HB,1 + epsilon_HB,2)/2 and K_12 = ((K_1^(1/3) + K_2^(1/3))/2)^3. Parameter vector z:
# [m, sigma/Å, epsilon/K, lambda_r, epsilon_HB/K, ln(K/Å³)] of LM, then of CA (the last 12 columns of the table).
const COMPS = ["LM", "CA"]
const MW = [156.27, 172.27]                                 # g/mol
const ZNAMES = ["m_LM", "sigma_LM", "epsilon_LM", "lambda_r_LM", "epsilon_HB_LM", "lnK_LM",
                "m_CA", "sigma_CA", "epsilon_CA", "lambda_r_CA", "epsilon_HB_CA", "lnK_CA"]

"The structure of the model; its values are placeholders, replaced by setparams!. Returns the model and the positions
of the self (i, i) and cross (LM, CA) entries of the association parameters."
function make_template()
    pair(c) = ((c, "H"), (c, "e"))
    m = SAFTVRMie(COMPS; userlocations = (;
            Mw = MW, segment = [3.0, 3.0], sigma = [4.5, 4.4], epsilon = [300.0, 310.0],
            lambda_r = [15.0, 16.0], lambda_a = [6.0, 6.0], n_H = [1, 1], n_e = [1, 1],
            epsilon_assoc = Dict(pair(c) => 2000.0 for c in COMPS),
            bondvol = Dict(pair(c) => 100e-30 for c in COMPS)),
        assoc_options = AssocOptions(combining = :dufal))
    A, B = m.params.epsilon_assoc.values, m.params.bondvol.values
    A.indices == B.indices || error("epsilon_assoc and bondvol differ in layout")
    self, cross = zeros(Int, length(COMPS)), Int[]
    for (idx, (i, j), _) in Clapeyron.indices(A)
        if i == j
            self[i] == 0 || error("species $i has more than one self-association pair")
            self[i] = idx
        else
            push!(cross, idx)
        end
    end
    (all(>(0), self) && length(cross) == 2) || error("expected one self pair per species and two cross pairs")
    return m, self, cross
end

"Sets the parameters z of both species and the cross terms in place."
function setparams!(m, z, self, cross)
    p = m.params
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
        p.epsilon_assoc.values.values[self[i]] = εhb[i]
        p.bondvol.values.values[self[i]] = K[i]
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
    for k in cross
        p.epsilon_assoc.values.values[k] = εhb12
        p.bondvol.values.values[k] = K12
    end
    return m
end

"The model of set n, from the row of group n of data/parameter_sets.csv (a fresh template for each set)."
function load_set(tab, n)
    r = tab[findfirst(==(n), String.(tab.group)), :]
    m, self, cross = make_template()
    return setparams!(m, [Float64(r[Symbol(c)]) for c in ZNAMES], self, cross)
end

molar_mass(x) = (x * MW[1] + (1 - x) * MW[2]) / 1000        # kg/mol
rho_liq(model, p, T, x) = molar_mass(x) / volume(model, p, T, [x, 1 - x]; phase = :liquid)

function main()
    open_log("model_density")
    params = readdata("parameter_sets.csv")
    models = Dict(n => load_set(params, n) for n in SETS)
    ref = SETS[1]                                           # the set of the lines of Fig. 1

    # 1. the parameter table holds the parameter sets of candidates.csv, and the models carry them
    cand = readdata("candidates.csv")
    for n in SETS
        r = cand[findfirst(==("bin_$n"), cand.name), :]
        t = params[findfirst(==(n), String.(params.group)), :]
        dtab = maximum(abs(Float64(t[Symbol(c)]) / Float64(r[Symbol(c)]) - 1) for c in ZNAMES)
        m = models[n]
        p = m.params
        got = [p.segment.values[1], p.sigma.values[1, 1] * 1e10, p.epsilon.values[1, 1], p.lambda_r.values[1, 1],
               p.epsilon_assoc[1, 1][1, 2], log(p.bondvol[1, 1][1, 2] * 1e30),
               p.segment.values[2], p.sigma.values[2, 2] * 1e10, p.epsilon.values[2, 2], p.lambda_r.values[2, 2],
               p.epsilon_assoc[2, 2][1, 2], log(p.bondvol[2, 2][1, 2] * 1e30)]
        want = [Float64(r[Symbol(c)]) for c in ZNAMES]
        dmod = maximum(abs.(got ./ want .- 1))
        check(dtab < 1e-12 && dmod < 1e-12, "set $n: the 12 parameters of parameter_sets.csv and of the model = " *
              @sprintf("candidates.csv (largest relative differences %.1e and %.1e)", dtab, dmod))
        e12, k12 = p.epsilon_assoc[1, 2][1, 2], p.bondvol[1, 2][1, 2]
        check(e12 ≈ (got[5] + got[11]) / 2 && k12 ≈ ((cbrt(p.bondvol[1, 1][1, 2]) + cbrt(p.bondvol[2, 2][1, 2])) / 2)^3,
              "set $n: cross-association by the :dufal rule")
        check(Clapeyron.mw(m) ≈ MW, "set $n: molar masses 156.27 and 172.27 g/mol")
    end

    # 2. volumes at the 36 viscosity points (0.1 and 5 MPa) = eos_points.csv of the entropy-scaling folder
    eos = readdata("eos_points.csv")
    eos = eos[in.(String.(eos.candidate), Ref(SETS)), :]    # the entropy-scaling folder also holds the other groups
    worst = 0.0
    for r in eachrow(eos)
        V = volume(models[String(r.candidate)], r.p_Pa, r.T_K, [r.x_LM, 1 - r.x_LM]; phase = :liquid)
        worst = max(worst, abs(V / r.V_m3_mol - 1))
    end
    # eos_points.csv keeps ten significant digits, so the stored volumes are rounded by up to 5e-10
    check(worst < 1e-9, @sprintf("volumes at the %d stored points equal eos_points.csv (largest relative difference %.1e)",
                                  nrow(eos), worst))

    # 3. measured points and literature points
    rho = read_runs(joinpath(DATA, "raw-rho-data.csv"))
    lit = readdata("literature_density.csv")
    lit = lit[290.0 .<= lit.T_K .<= 345.0, :]
    pts = DataFrame(source = String[], menthol = String[], mixture = String[], x_LM = Float64[], T_K = Float64[],
                    rho_exp_kg_m3 = Float64[])
    for r in eachrow(rho)
        push!(pts, ("this work", "L", r.mixture, r.x_LM, r.T_K, r.value))
    end
    for r in eachrow(lit)
        push!(pts, (r.source, r.menthol, r.mixture, r.x_LM, r.T_K, r.rho_kg_m3))
    end
    for n in SETS
        pts[!, "rho_$(n)_kg_m3"] = [rho_liq(models[n], P_LOW, r.T_K, r.x_LM) for r in eachrow(pts)]
        pts[!, "dev_$(n)_pct"] = 100 .* (pts.rho_exp_kg_m3 ./ pts[!, "rho_$(n)_kg_m3"] .- 1)
    end
    ours = pts.source .== "this work"
    for n in SETS
        aard = sum(abs.(pts[ours, "dev_$(n)_pct"])) / count(ours)
        want = cand[findfirst(==("bin_$n"), cand.name), :AARD_rho_pct]
        check(abs(aard - want) < 1e-5, @sprintf("set %s: AARD of the %d measured densities %.5f %% (candidates.csv: %.5f %%)",
                                                n, count(ours), aard, want))
    end
    for s in unique(pts.source[.!ours]), mix in ("1:1", "1:2")
        k = (pts.source .== s) .& (pts.mixture .== mix)
        any(k) || continue
        d = pts[k, "dev_$(ref)_pct"]
        say(@sprintf("%-13s %s: %2d points, deviation from set %s %+.3f to %+.3f %% (mean %+.3f %%)", s, mix, count(k),
                     ref, minimum(d), maximum(d), sum(d) / length(d)))
    end
    spread = maximum(maximum(abs.(pts[!, "rho_$(n)_kg_m3"] ./ pts[!, "rho_$(ref)_kg_m3"] .- 1)) for n in SETS) * 100
    say(@sprintf("the %d sets differ from set %s by at most %.4f %% at these points", length(SETS), ref, spread))

    # 4. curves at 0.1 MPa
    Ts = collect(288.15:0.5:348.15)
    cur = DataFrame(set = String[], mixture = String[], x_LM = Float64[], p_Pa = Float64[], T_K = Float64[],
                    rho_kg_m3 = Float64[])
    for n in SETS, mix in MIXTURES, T in Ts
        push!(cur, (n, mix, XLM[mix], P_LOW, T, rho_liq(models[n], P_LOW, T, XLM[mix])))
    end
    check(all(isfinite, cur.rho_kg_m3) && all(850 .< cur.rho_kg_m3 .< 910), "curves: $(nrow(cur)) finite liquid densities")
    mono = all(all(diff(cur[(cur.set .== n) .& (cur.mixture .== mix), :rho_kg_m3]) .< 0) for n in SETS, mix in MIXTURES)
    check(mono, "every curve falls with temperature")

    hdr = "# Liquid density of the SAFT-VR Mie parameter sets (Clapeyron, built from data/parameter_sets.csv), by model_density.jl"
    open(joinpath(DATA, "saft_density_curves.csv"), "w") do io
        println(io, hdr)
        CSV.write(io, cur; append = true, writeheader = true)
    end
    open(joinpath(DATA, "saft_density_points.csv"), "w") do io
        println(io, hdr)
        println(io, "# measured densities of this work (22) and of the literature at 290-345 K, at 0.1 MPa; dev = 100 (rho_exp/rho_set - 1)")
        CSV.write(io, pts; append = true, writeheader = true)
    end
    say("written: data/saft_density_curves.csv ($(nrow(cur)) rows), data/saft_density_points.csv ($(nrow(pts)) rows)")
    close_log()
end

main()
