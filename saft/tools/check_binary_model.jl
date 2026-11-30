# Checks of the binary model of bin_common.jl, before any fit:
#   1. In-place parameters: for random parameter vectors, the template with setparams! gives the same parameters, cross
#      terms included, and the same liquid volumes as a model built from scratch with the same parameters and
#      AssocOptions(combining = :dufal).
#   2. The cross terms follow the formulas of the combining rules in the header of bin_common.jl.
#   3. Two identical species: with the same parameters for LM and CA, the mixture has the density of a one-component
#      model with these parameters and the molar mass of the mixture, at the data points (22: LM:CA 1:1 and 1:2).
#   4. Derivatives: the residuals computed with ForwardDiff duals carry the Float64 values, and the Jacobian of each
#      parameter agrees with central differences.
#   5. Threads and the template: residuals computed on 8 threads equal those computed one after the other, and the
#      template's parameters (values and layout) are unchanged after all the calls.
#   6. No association (epsilon_HB = 0 for both species): finite residuals and nonbonded fractions of 1.
# Run from this folder:
#   julia -t 8 --project=julia_env tools/check_binary_model.jl
include(joinpath(@__DIR__, "..", "bin_common.jl"))
using Random

tmpl = make_template()
snap = deepcopy(tmpl.params)          # to check that the template is never modified
data = load_density()
rng  = MersenneTwister(1)
ok   = Bool[]
check(name, cond) = (push!(ok, cond); @printf("  %-74s %s\n", name, cond ? "ok" : "FAILED"))
pair(c) = ((c, "H"), (c, "e"))

# a model built from scratch with the parameters z
function fresh_model(z)
    SAFTVRMie(COMPS; userlocations = (;
            Mw = MW, segment = [z[1], z[7]], sigma = [z[2], z[8]], epsilon = [z[3], z[9]],
            lambda_r = [z[4], z[10]], lambda_a = [LAMBDA_A, LAMBDA_A], n_H = [1, 1], n_e = [1, 1],
            epsilon_assoc = Dict(pair("LM") => z[5], pair("CA") => z[11]),
            bondvol = Dict(pair("LM") => exp(z[6]) * 1e-30, pair("CA") => exp(z[12]) * 1e-30)),
        assoc_options = AssocOptions(combining = COMBINING))
end
# association values as a Dict (i, j, a, b) => value
assocdict(A) = Dict((i, j, a, b) => A.values[idx] for (idx, (i, j), (a, b)) in CL.indices(A))
# a random parameter vector of moderate values (sigma follows m, so that m sigma³ stays near that of the mixture)
function randz(rng)
    z = Float64[]
    for _ in 1:2
        m = 2 + 3rand(rng)
        append!(z, [m, 4.46 * cbrt(3 / m) * (0.97 + 0.06rand(rng)), 380 + 120rand(rng), 12 + 12rand(rng),
                    500 + 3500rand(rng), log(1 + 499rand(rng))])
    end
    return z
end
relerr(a, b) = abs(a - b) / max(abs(a), abs(b), 1e-300)

println("1-2. In-place parameters against models built from scratch (5 random parameter vectors):")
for t in 1:5
    z = randz(rng)
    mi = model_at(tmpl, z)
    mf = fresh_model(z)
    pin, pfr = mi.params, mf.params
    e_pair = maximum(maximum(relerr.(getfield(pin, s).values, getfield(pfr, s).values)) for s in (:sigma, :epsilon, :lambda_r, :lambda_a))
    e_seg = maximum(relerr.(pin.segment.values, pfr.segment.values))
    da_i, da_f = assocdict(pin.epsilon_assoc.values), assocdict(pfr.epsilon_assoc.values)
    db_i, db_f = assocdict(pin.bondvol.values), assocdict(pfr.bondvol.values)
    same_keys = Set(keys(da_i)) == Set(keys(da_f)) && Set(keys(db_i)) == Set(keys(db_f))
    e_assoc = same_keys ? maximum(max(relerr(da_i[k], da_f[k]), relerr(db_i[k], db_f[k])) for k in keys(da_i)) : Inf
    vv = [(vliq(mi, d.p, T, d.x), vliq(mf, d.p, T, d.x)) for d in data for T in (d.T[1], d.T[end])]
    e_rho = maximum(relerr(a, b) for (a, b) in vv)
    s1, s2 = z[2], z[8]; s12 = (s1 + s2) / 2
    f_sigma = relerr(pin.sigma.values[1, 2], s12 * 1e-10)
    f_eps = relerr(pin.epsilon.values[1, 2], sqrt(z[3] * z[9] * s1^3 * s2^3) / s12^3)
    f_lam = relerr(pin.lambda_r.values[1, 2], 3 + sqrt((z[4] - 3) * (z[10] - 3)))
    cross = [k for k in keys(da_i) if k[1] != k[2]]
    K1, K2 = exp(z[6]), exp(z[12])
    f_ehb = maximum(relerr(da_i[k], (z[5] + z[11]) / 2) for k in cross)
    f_K = maximum(relerr(db_i[k], ((cbrt(K1) + cbrt(K2)) / 2)^3 * 1e-30) for k in cross)
    @printf("  set %d: max rel. diff. pair %.1e, segment %.1e, association %.1e, liquid volume %.1e; %d cross pairs\n",
            t, e_pair, e_seg, e_assoc, e_rho, length(cross))
    @printf("         formulas: sigma_12 %.1e, epsilon_12 %.1e, lambda_r,12 %.1e, epsilon_HB,12 %.1e, K_12 %.1e\n",
            f_sigma, f_eps, f_lam, f_ehb, f_K)
    check("set $t: same parameters as a model built from scratch", same_keys && max(e_pair, e_seg, e_assoc) < 1e-12)
    check("set $t: same liquid volumes (all finite)", all(v -> all(isfinite, v), vv) && e_rho < 1e-10)
    check("set $t: cross terms follow the combining rules, 2 cross pairs (H-e, e-H)",
          length(cross) == 2 && max(f_sigma, f_eps, f_lam, f_ehb, f_K) < 1e-12)
end

println("\n3. Two identical species against a one-component model:")
first_err = Ref("")
function vtry(m, p, T, x)
    try
        return volume(m, p, T, x; phase = :liquid, threaded = false)
    catch e
        isempty(first_err[]) && (first_err[] = sprint(showerror, e)[1:min(end, 300)])
        return NaN
    end
end
# CA = LM with every parameter times 1 + 1e-9: exactly identical species make Clapeyron's association solver fail at
# some points (the site matrix collapses to 1x1; a BoundsError, counted below), an edge case that distinct species
# never reach (see the scan of delta)
for t in 1:3
    z = randz(rng)
    z[7:12] .= z[1:6] .* (1 + 1e-9)
    mb = model_at(tmpl, z)
    e, nbad = 0.0, 0
    for d in data
        mo = SAFTVRMie(["X"]; userlocations = (; Mw = [d.M * 1e3], segment = [z[1]], sigma = [z[2]], epsilon = [z[3]],
                lambda_r = [z[4]], lambda_a = [LAMBDA_A], n_H = [1], n_e = [1],
                epsilon_assoc = Dict(pair("X") => z[5]), bondvol = Dict(pair("X") => exp(z[6]) * 1e-30)))
        for T in d.T
            vb, vo = vtry(mb, d.p, T, d.x), vtry(mo, d.p, T, [1.0])
            (isfinite(vb) && isfinite(vo)) || (nbad += 1; continue)
            e = max(e, relerr(vb, vo))
        end
    end
    @printf("  set %d (CA = LM x (1 + 1e-9)): max rel. diff. of the liquid volume %.1e over the %d points; %d not computed\n", t, e,
            sum(d -> length(d.T), data), nbad)
    check("set $t: nearly identical species give the one-component density", nbad == 0 && e < 1e-7)
end
nexact = 0
for t in 1:3
    z = randz(MersenneTwister(100 + t)); z[7:12] .= z[1:6]
    mb = model_at(tmpl, z)
    global nexact += count(!isfinite(vtry(mb, d.p, T, d.x)) for d in data for T in d.T)
end
println("  exactly identical species: $nexact of 99 points not computed (known edge case of the association solver)")
isempty(first_err[]) || println("  first error: ", first_err[])
# nearly identical species at 1:1: does the liquid volume fail when the two species differ slightly?
println("  nearly identical species at LM:CA 1:1 (CA = LM with every parameter times 1 + delta), points not computed of 11:")
for delta in (0.0, 1e-9, 1e-6, 1e-4, 1e-3, 1e-2, 0.1)
    z = randz(MersenneTwister(7))
    z[7:12] .= z[1:6] .* (1 + delta)
    mb = model_at(tmpl, z)
    n = count(T -> !isfinite(vtry(mb, data[1].p, T, data[1].x)), data[1].T)
    @printf("    delta = %-6g %d\n", delta, n)
end

println("\n4. Derivatives:")
z0 = [3.0, 4.6, 420.0, 18.0, 2000.0, log(100.0), 3.5, 4.4, 380.0, 16.0, 3000.0, log(30.0)]
r0 = residuals(tmpl, z0, data)
TagT = typeof(ForwardDiff.Tag(sin, Float64))      # a registered tag, so that nested duals can be ordered
rD = residuals(tmpl, ForwardDiff.Dual{TagT}.(z0, 1.0), data)
e_val = maximum(abs.(ForwardDiff.value.(rD) .- r0))
J = ForwardDiff.jacobian(z -> residuals(tmpl, z, data), z0)
Jfd = similar(J)
for k in 1:12
    h = 1e-6 * max(abs(z0[k]), 1.0)
    zp, zm = copy(z0), copy(z0)
    zp[k] += h; zm[k] -= h
    Jfd[:, k] = (residuals(tmpl, zp, data) .- residuals(tmpl, zm, data)) ./ (2h)
end
@printf("  S at z0 = %.3e; values with duals differ by %.1e\n", objective(r0), e_val)
println("  norm of each Jacobian column, AD and central differences, and their max relative difference:")
e_col = Float64[]
for k in 1:12
    na, nf = sqrt(sum(abs2, J[:, k])), sqrt(sum(abs2, Jfd[:, k]))
    ek = maximum(abs.(J[:, k] .- Jfd[:, k])) / max(maximum(abs.(Jfd[:, k])), 1e-300)
    push!(e_col, ek)
    @printf("    %-14s AD %.4e  FD %.4e  rel. diff. %.1e\n", ZNAMES[k], na, nf, ek)
end
check("duals carry the Float64 values", e_val < 1e-14)
check("Jacobian finite and in agreement with central differences (1e-5)", all(isfinite, J) && maximum(e_col) < 1e-5)

println("\n5. Threads and the template:")
Zs = [randz(rng) for _ in 1:16]
seq = [residuals(tmpl, z, data) for z in Zs]
par = Vector{Vector{Float64}}(undef, length(Zs))
Threads.@threads for k in eachindex(Zs)
    par[k] = residuals(tmpl, Zs[k], data)
end
Threads.@threads for k in eachindex(Zs)       # Jacobians on the threads too
    ForwardDiff.jacobian(z -> residuals(tmpl, z, data), Zs[k])
end
same_par = all(isequal(seq[k], par[k]) for k in eachindex(Zs))
unchanged = all(isequal(getfield(snap, s).values, getfield(tmpl.params, s).values) for s in (:Mw, :segment, :sigma, :lambda_a, :lambda_r, :epsilon)) &&
            all(isequal(getfield(snap, s).values.values, getfield(tmpl.params, s).values.values) &&
                isequal(getfield(snap, s).values.indices, getfield(tmpl.params, s).values.indices) for s in (:epsilon_assoc, :bondvol))
@printf("  %d threads, %d parameter vectors\n", Threads.nthreads(), length(Zs))
check("residuals on threads equal those computed one after the other", same_par)
check("template parameters unchanged (values and association layout)", unchanged)

println("\n6. No association (epsilon_HB = 0 for both species):")
zn = copy(z0); zn[5] = 0.0; zn[11] = 0.0
rn = residuals(tmpl, zn, data)
Xn = xfrac(tmpl, zn)
@printf("  S = %.3e; X_LM %.6f, X_CA %.6f\n", objective(rn), Xn[1], Xn[2])
check("finite residuals and X = 1 without association", all(isfinite, rn) && all(x -> abs(x - 1) < 1e-12, Xn))
unchanged2 = all(isequal(getfield(snap, s).values.indices, getfield(tmpl.params, s).values.indices) for s in (:epsilon_assoc, :bondvol))
check("template association layout unchanged after epsilon_HB = 0", unchanged2)

println("\nAll checks passed: ", all(ok))
