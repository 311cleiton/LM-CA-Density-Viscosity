# Checks tasks 1 and 2 of this folder and the candidates' rows in the Clapeyron database, without running the scan
# again (Section 4.7 of reports/2026-11-10-TODO-SAFTVRMie-map-Bergua-2022.md):
#   1. data: the extraction of Bergua et al. (2022) and Dietz et al. (2019), run again from the SI files into a temporary
#      folder, gives files identical to CSV/bergua2022_LM_CA.csv and CSV/dietz2019_psat_LM1_CA1.csv;
#   2. Jacobians of the density residuals (ForwardDiff, implicit_ad) against central differences at the candidates;
#   3. stored points: 24 eligible points of CSV/scan_eval.csv evaluated again (S, X, S_kappa, deviations of kappa_T);
#      8 of them fitted again from their Latin-hypercube starts with the settings of the scan (4096 starts, seed 7,
#      200 iterations): same parameters and objective as CSV/scan_fits.csv;
#   4. database rows: identical to those of tools/store_candidates.jl; the models loaded by name, without assoc_options,
#      have the parameters of CSV/candidates.csv, cross terms included, as set by setparams! with the :dufal rule;
#   5. properties of the database models: kappa_T, u, C_p,m and alpha at the temperatures of Bergua et al. compared with
#      CSV/candidates_props.csv, X with CSV/candidates.csv, and the vapor pressures of 1:1 (total and partial) at the
#      temperatures of Dietz et al. compared with CSV/candidates_psat.csv;
#   6. two identical species: for each species of each candidate, a binary of the species with itself (relative
#      difference 1e-9) has the molar volume, kappa_T and C_p,res of the pure species, and at the saturation pressure of
#      the pure species its liquid and vapor at y = x have the pure volumes and equal fugacity coefficients (chemical
#      potentials by central differences: ForwardDiff gives wrong composition derivatives of the association term for
#      two nearly identical species in a strongly associating liquid); 6b. for the candidates themselves, the chemical
#      potentials of the liquid by ForwardDiff (used by Clapeyron's bubble_pressure) agree with central differences;
#   7. stability of the liquid of each candidate: grid tangent-plane distance at the conditions of our density and of the
#      data of Bergua et al.; Clapeyron's tpd at the conditions of our density.
#
# Run from this folder (after tools/store_candidates.jl):
#   julia -t 8 --project=julia_env tools/verify_bin.jl
include(joinpath(@__DIR__, "..", "bin_common.jl"))
include(joinpath(@__DIR__, "..", "bin_eval.jl"))
include(joinpath(@__DIR__, "store_candidates.jl"))           # candidate_table, all_rows, CANDIDATES (main() not run)

const HERE = normpath(joinpath(@__DIR__, ".."))
println("================ VERIFICATION: saft (p03-viscosity) ================")
println("Clapeyron ", pkgversion(Clapeyron), " from ", pkgdir(Clapeyron), "; threads: ", Threads.nthreads())
ok_all = true
check(ok) = (global ok_all &= ok; ok)
mark(ok) = check(ok) ? "ok" : "PROBLEM"

data = load_density()
tmpl = make_template()
B    = load_bergua()
DZ   = load_dietz()
jb   = joback_ideal()
S_ref, S_tol2 = S_tolerances()
C    = candidate_table()
cand = ["bin_" * n for n in CANDIDATES]
zof(c) = [parse(Float64, c[n]) for n in ZNAMES]

# ------------------------------------------------------------------ 1. data
println("\n1. data extracted again from the SI files (../literature/papers_LMCA) into a temporary folder:")
tmp = mktempdir()
for (script, file) in (("extract_bergua.jl", "bergua2022_LM_CA.csv"), ("extract_dietz.jl", "dietz2019_psat_LM1_CA1.csv"))
    out = joinpath(tmp, file)
    cmd = `$(Base.julia_cmd()) --startup-file=no $(joinpath(@__DIR__, script)) $(joinpath(HERE, "..", "literature", "papers_LMCA")) $out`
    log = try
        read(pipeline(cmd; stderr = devnull), String)
    catch err
        "the script failed: " * sprint(showerror, err)
    end
    passed = occursin("All checks passed: true", log)
    same = isfile(out) && read(out, String) == read(joinpath(HERE, "CSV", file), String)
    @printf("   %-20s checks of the script passed: %s; output identical to CSV/%s: %s  %s\n", script, passed, file, same,
            mark(passed && same))
end

# ------------------------------------------------------------------ 2. Jacobians
println("\n2. Jacobians of the density residuals at the candidates, ForwardDiff against central differences with the steps")
println("   1e-6, 1e-4 and 1e-2 times max(|z|, 1): for each column the step of best agreement (a small column")
println("   needs a larger step to rise above the noise of the residuals); largest")
println("   relative difference over the 12 columns, its column and step:")
for n in cand
    z = zof(C[n])
    f(x) = residuals(tmpl, x, data)
    J = ForwardDiff.jacobian(f, z)
    d, hq = fill(Inf, 12), zeros(12)
    for q in 1:12, hrel in (1e-6, 1e-4, 1e-2)
        h = hrel * max(abs(z[q]), 1.0)
        zp, zm = copy(z), copy(z)
        zp[q] += h
        zm[q] -= h
        fd = (f(zp) - f(zm)) / (2h)
        dq = maximum(abs.(J[:, q] - fd)) / max(maximum(abs.(fd)), 1e-300)
        dq < d[q] && ((d[q], hq[q]) = (dq, hrel))
    end
    q = argmax(d)
    @printf("   %-7s %.1e (%s, step %.0e; largest column of J %.1e, this column %.1e)  %s\n", n, d[q], ZNAMES[q], hq[q],
            maximum(abs.(J)), maximum(abs.(J[:, q])), mark(maximum(d) < 1e-4))
end

# ------------------------------------------------------------------ 3. stored points
println("\n3a. 24 eligible points of CSV/scan_eval.csv (S <= S_ref) evaluated again:")
EV = read_table(joinpath(HERE, "CSV", "scan_eval.csv"))
st_ev = column(EV, "start"; T = Int)
elig = findall(==("true"), column(EV, "eligible"; T = String))
samp = sort(shuffle(MersenneTwister(11), elig)[1:24])
ZE = hcat([column(EV, nm) for nm in ZNAMES]...)
Sst, Xst, Skst = column(EV, "S"), column(EV, "X_all"), column(EV, "S_kappa")
kst = (column(EV, "RDkT_mean_1_1"), column(EV, "RDkT_mean_1_2"))
dev3 = Vector{NTuple{5,Float64}}(undef, length(samp))
okst = fill(false, length(samp))
Threads.@threads :dynamic for q in eachindex(samp)
    i = samp[q]
    e = eval_point(tmpl, ZE[i, :], data, B, jb, S_ref, S_tol2)
    mk(v) = sum(v) / length(v)
    dev3[q] = (abs(e.S / Sst[i] - 1), abs(e.Xall - Xst[i]), abs(e.S_kappa / Skst[i] - 1), abs(mk(e.rdkT[1]) - kst[1][i]),
               abs(mk(e.rdkT[2]) - kst[2][i]))
    okst[q] = e.eligible1
end
w = [maximum(getindex.(dev3, k)) for k in 1:5]
@printf("   largest differences: S %.1e (relative), X %.1e, S_kappa %.1e (relative), mean RD of kappa_T %.1e and %.1e\n", w...)
@printf("   (the file keeps 10 significant digits of the parameters and 7 of S); all still eligible: %s  %s\n", all(okst),
        mark(w[1] < 1e-5 && w[2] < 1e-5 && w[3] < 1e-4 && w[4] < 1e-3 && w[5] < 1e-3 && all(okst)))

println("3b. 8 of these points fitted again from their Latin-hypercube starts (seed 7, 4096 starts, stage 1, then 200")
println("   iterations of all 12 parameters), as in PE_bin_scan.jl:")
src = replace(read(joinpath(HERE, "PE_bin_scan.jl"), String), "\r\n" => "\n")
for fname in ("draws", "fit_start")
    mt = match(Regex("\nfunction $fname\\(.*?\nend\n", "s"), src)
    mt === nothing && error("PE_bin_scan.jl: function $fname not found")
    include_string(Main, mt.match, "PE_bin_scan.jl ($fname)")
end
lo, hi = [BOUNDS_LO; BOUNDS_LO], [BOUNDS_HI; BOUNDS_HI]
maxit1, maxit2 = 200, 200
FI = read_table(joinpath(HERE, "CSV", "scan_fits.csv"))
st_fi = column(FI, "start"; T = Int)
Sfi = column(FI, "S")
ZF = hcat([column(FI, nm) for nm in ZNAMES]...)
Zd = draws(MersenneTwister(7), 4096)
refit = st_ev[samp[1:3:end]][1:8]
res3 = Vector{Any}(undef, length(refit))
Threads.@threads :dynamic for q in eachindex(refit)
    res3[q] = fit_start(Zd[refit[q], :])
end
for (q, s) in enumerate(refit)
    k = findfirst(==(s), st_fi)
    f = res3[q]
    dz = maximum(abs.(f.z .- ZF[k, :]) ./ max.(abs.(ZF[k, :]), 1.0))
    @printf("   start %4d: S %.6e (stored %.6e), largest relative difference of the parameters %.1e, %d iterations  %s\n",
            s, f.S, Sfi[k], dz, f.it, mark(abs(f.S / Sfi[k] - 1) < 1e-5 && dz < 1e-6))
end

# ------------------------------------------------------------------ 4. database rows
println("\n4. database rows of the candidates (", joinpath(pkgdir(Clapeyron), "database", "SAFT", "SAFTVRMie"), "):")
db = joinpath(pkgdir(Clapeyron), "database", "SAFT", "SAFTVRMie")
normpath(db) == normpath(DB_DIR) || println("   NOTE: Clapeyron is loaded from another folder than the one store_candidates.jl writes to")
like_want, assoc_want = all_rows(C)
like_have = filter(l -> occursin(r"^(LM|CA)_bin2_", l), readlines(joinpath(db, "SAFTVRMie_like.csv")))
assoc_have = filter(l -> occursin(r"^(LM|CA)_bin2_", l), readlines(joinpath(db, "SAFTVRMie_assoc.csv")))
@printf("   like rows identical to those of store_candidates.jl: %s (%d); assoc rows: %s (%d)  %s\n",
        like_have == like_want, length(like_have), assoc_have == assoc_want, length(assoc_have),
        mark(like_have == like_want && assoc_have == assoc_want))
models = Dict{String,Any}()
for n in cand
    nm = n[5:end]
    m = SAFTVRMie(collect(species_names(nm)))
    ref = model_at(tmpl, zof(C[n]))
    p, pr = m.params, ref.params
    dmat(a, b) = maximum(abs.(a .- b) ./ abs.(b))
    dpar = maximum([dmat(p.segment.values, pr.segment.values), dmat(p.sigma.values, pr.sigma.values),
                    dmat(p.epsilon.values, pr.epsilon.values), dmat(p.lambda_r.values, pr.lambda_r.values),
                    dmat(p.lambda_a.values, pr.lambda_a.values), dmat(p.Mw.values, pr.Mw.values)])
    # association: every (species, site) pair of the template must be in the loaded model with the same values
    da = 0.0
    pairs = 0
    for (idx, (i, j), (a, b)) in CL.indices(pr.epsilon_assoc.values)
        ea = p.epsilon_assoc[i, j][a, b]
        ka = p.bondvol[i, j][a, b]
        da = max(da, abs(ea / pr.epsilon_assoc.values.values[idx] - 1), abs(ka / pr.bondvol.values.values[idx] - 1))
        pairs += 1
    end
    nloaded = length(p.epsilon_assoc.values.values)
    sites = m.sites.sites == [["H", "e"], ["H", "e"]]
    noopt = m.assoc_options.combining == :nocombining
    @printf("   %-7s largest relative difference: like and cross parameters %.1e; association %.1e (%d pairs of the fits, %d loaded); sites %s; loaded with default assoc_options: %s  %s\n",
            n, dpar, da, pairs, nloaded, sites, noopt, mark(dpar < 1e-9 && da < 1e-9 && pairs == nloaded && sites && noopt))
    models[n] = m
end
others = SAFTVRMie(["methane", "water", "methanol"])
println("   other species still load from the edited files: ", join(Clapeyron.component_list(others), ", "),
        "; water sites ", join(others.sites.sites[2], "+"))

# ------------------------------------------------------------------ 5. properties of the database models
println("\n5. properties of the database models compared with the stored values:")
PR = read_table(joinpath(HERE, "CSV", "candidates_props.csv"))
PS = read_table(joinpath(HERE, "CSV", "candidates_psat.csv"))
prn = column(PR, "name"; T = String)
prl = column(PR, "LMCA"; T = String)
psn = column(PS, "name"; T = String)
for n in cand
    m = models[n]
    dk, du, dc, dl = 0.0, 0.0, 0.0, 0.0
    for b in B
        pr = bergua_props(m, b, jb)
        k = findall(i -> prn[i] == n && prl[i] == b.label, eachindex(prn))
        length(k) == length(b.T) || error("candidates_props.csv: $(n) $(b.label) has $(length(k)) rows")
        dk = max(dk, maximum(abs.(1e9 .* pr.kT ./ column(PR, "kappaT_model_1_GPa")[k] .- 1)))
        du = max(du, maximum(abs.(pr.u ./ column(PR, "u_model_m_s")[k] .- 1)))
        dc = max(dc, maximum(abs.(pr.cp ./ column(PR, "Cp_model_J_mol_K")[k] .- 1)))
        dl = max(dl, maximum(abs.(pr.alpha ./ column(PR, "alpha_model_1_K")[k] .- 1)))
    end
    V = vliq(m, 1e5, 298.15, [0.5, 0.5])
    Xs = CL.X(m, V, 298.15, [0.5, 0.5])
    Xall = 0.5 * sum(Xs[1]) / 2 + 0.5 * sum(Xs[2]) / 2
    dX = abs(Xall - parse(Float64, C[n]["X_all"]))
    ps = psat_point(m, DZ.T)
    k = findfirst(==(n), psn)
    want = [column(PS, c)[k] for c in ("p_313", "p_333", "p_353", "p_373")]
    wLM = [column(PS, c)[k] for c in ("pLM_313", "pLM_333", "pLM_353", "pLM_373")]
    wCA = [column(PS, c)[k] for c in ("pCA_313", "pCA_333", "pCA_353", "pCA_373")]
    dp = maximum(abs.([ps.p ./ want; ps.pLM ./ wLM; ps.pCA ./ wCA] .- 1))
    # stored digits: kappa_T 6, u and C_p,m 2 decimals, alpha 7, X 6 decimals, vapor pressures 4
    @printf("   %-7s largest relative difference: kappa_T %.1e, u %.1e, C_p,m %.1e, alpha %.1e; X %.6f (difference %.1e); vapor pressures %.1e  %s\n",
            n, dk, du, dc, dl, Xall, dX, dp, mark(dk < 2e-6 && du < 1e-5 && dc < 3e-5 && dl < 1e-6 && dX < 1e-6 && dp < 1e-3))
end

# ------------------------------------------------------------------ 6. two identical species
println("\n6. two identical species: binary of each species with itself (CA = LM (1 + 1e-9)) compared with the pure")
println("   species, at 298.15 and 343.15 K, 1 bar, x = 0.5; phase equilibrium at the saturation pressure of the pure")
println("   (checked directly, because Clapeyron's bubble_pressure can return NaN for such binaries of nearly identical species;")
println("   (checked directly, because Clapeyron's bubble_pressure returned NaN for some of these binaries in a first run;")
println("   chemical potentials by central differences of A_res, because ForwardDiff gives wrong composition derivatives of")
println("   the association term for two nearly identical species in a strongly associating liquid, see 6b):")
# residual chemical potentials mu_res_i/RT by central differences of A_res(V, T, n) in n_i (V, T and the other n fixed)
function mu_res_fd(m, V, T, n; h = 1e-6)
    R = CL.Rgas(m)
    e(i) = h .* (eachindex(n) .== i)
    return [(CL.eos_res(m, V, T, n .+ e(i)) - CL.eos_res(m, V, T, n .- e(i))) / (2h * R * T) for i in eachindex(n)]
end
mu_res_ad(m, V, T, n) = CL.VT_chemical_potential_res(m, V, T, n) ./ (CL.Rgas(m) * T)
function pure_model(zs, name)
    pair = ((name, "H"), (name, "e"))
    SAFTVRMie([name]; userlocations = (; Mw = [160.0], segment = [zs[1]], sigma = [zs[2]], epsilon = [zs[3]],
                                       lambda_r = [zs[4]], lambda_a = [LAMBDA_A], n_H = [1], n_e = [1],
                                       epsilon_assoc = Dict(pair => zs[5]), bondvol = Dict(pair => exp(zs[6]) * 1e-30)))
end
for n in cand, (s, off) in (("LM", 0), ("CA", 6))
    zs = zof(C[n])[off+1:off+6]
    mb = model_at(tmpl, [zs; zs .* (1 + 1e-9)])
    mp = pure_model(zs, "X")
    dv, dk, dc = 0.0, 0.0, 0.0
    for T in (298.15, 343.15)
        vb = vliq(mb, 1e5, T, [0.5, 0.5])
        vp = vliq(mp, 1e5, T, [1.0])
        dv = max(dv, abs(vb / vp - 1))
        dk = max(dk, abs(CL.VT_isothermal_compressibility(mb, vb, T, [0.5, 0.5]) / CL.VT_isothermal_compressibility(mp, vp, T, [1.0]) - 1))
        cb = CL.VT_isobaric_heat_capacity(mb, vb, T, [0.5, 0.5]) - CL.VT_isobaric_heat_capacity(mb.idealmodel, vb, T, [0.5, 0.5])
        cp = CL.VT_isobaric_heat_capacity(mp, vp, T, [1.0]) - CL.VT_isobaric_heat_capacity(mp.idealmodel, vp, T, [1.0])
        dc = max(dc, abs(cb - cp))
    end
    pp, vl, vv = saturation_pressure(mp, 353.0)
    x = [0.5, 0.5]
    vlb = volume(mb, pp, 353.0, x; phase = :liquid)
    vvb = volume(mb, pp, 353.0, x; phase = :vapour)
    dvs = max(abs(vlb / vl - 1), abs(vvb / vv - 1))
    RT = CL.Rgas(mb) * 353.0
    lnphiL = mu_res_fd(mb, vlb, 353.0, x) .- log(pp * vlb / RT)          # x sums to 1 mol: vlb is the molar volume
    lnphiV = mu_res_fd(mb, vvb, 353.0, x) .- log(pp * vvb / RT)
    dphi = maximum(abs.(lnphiL .- lnphiV))
    dad = maximum(abs.(mu_res_ad(mb, vlb, 353.0, x) .- mu_res_fd(mb, vlb, 353.0, x)))
    @printf("   %-7s %s: molar volume %.1e, kappa_T %.1e (relative), C_p,res %.1e J/mol/K; at p_sat = %.4g Pa: volumes %.1e (relative), ln phi liquid - vapor %.1e (ForwardDiff - differences in the liquid: %.1e)  %s\n",
            n, s, dv, dk, dc, pp, dvs, dphi, dad, mark(dv < 1e-7 && dk < 1e-6 && dc < 1e-4 && dvs < 1e-6 && dphi < 1e-6))
end
println("6b. the candidates (database models): residual chemical potentials of the liquid of 1:1 at 1 bar, 313 and 353 K,")
println("   by ForwardDiff (as in bubble_pressure) and by central differences of A_res; largest difference (in RT):")
for n in cand
    m = models[n]
    d = 0.0
    for T in (313.0, 353.0)
        V = vliq(m, 1e5, T, [0.5, 0.5])
        d = max(d, maximum(abs.(mu_res_ad(m, V, T, [0.5, 0.5]) .- mu_res_fd(m, V, T, [0.5, 0.5]))))
    end
    @printf("   %-7s %.1e  %s\n", n, d, mark(d < 1e-6))
end

# ------------------------------------------------------------------ 7. stability
println("\n7. stability of the liquid of the database models: grid tangent-plane distance (lowest value; unstable below")
@printf("   %.0e) at the 22 points of our density and the 38 points of Bergua et al.; Clapeyron's tpd at the 22 points:\n", TPD_TOL)
bdata = [MixData("Bergua " * b.label, b.label, b.x, b.T, b.rho, P_BERGUA, b.M) for b in B]
for n in cand
    m = models[n]
    s1 = stability(m, data)
    s2 = stability(m, bdata)
    nfail, nneg, tmin = 0, 0, Inf
    for d in data, T in d.T
        r = try
            CL.tpd(m, d.p, T, d.x)
        catch
            nothing
        end
        if r === nothing
            nfail += 1
            continue
        end
        vals = r[2]
        isempty(vals) && continue
        tmin = min(tmin, minimum(vals))
        minimum(vals) < TPD_TOL && (nneg += 1)
    end
    @printf("   %-7s our density: %s (lowest %.1e, largest sum z phi %.1e); Bergua et al.: %s (lowest %.1e); tpd: %d points with a phase below %.0e, %d failed%s  %s\n",
            n, s1.status, s1.tpd, s1.pbubble_rel, s2.status, s2.tpd, nneg, TPD_TOL, nfail,
            isfinite(tmin) ? @sprintf(", lowest %.1e", tmin) : "", mark(s1.status == :stable && s2.status == :stable && nneg == 0))
end

println("\nAll checks passed: $ok_all")
