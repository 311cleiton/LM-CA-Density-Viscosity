# prepare_data.jl: copies the inputs of the manuscript figures and of the blueprint into figures/data/ and records where
# they come from.
#
# The sources are the folders of p03-viscosity: data/density (our density and the literature densities), saft
# (SAFT-VR Mie parameter sets fitted to LM:CA 1:1 and 1:2) and entropy_scaling (entropy scaling with these sets).
# They are only read. Each file is copied unchanged, except:
#   - our density: the runs of LM:CA 1:1 and 1:2 of the laboratory file data/density/raw-rho-data.csv, every line
#     copied verbatim (the file also holds a run of another composition, which the manuscript does not report);
#   - the literature densities, which data/density keeps as Julia code and which are written here as a CSV table.
# data/PROVENANCE.csv lists every file with its source and SHA-256 checksum.
#
# Run from figures/:  julia --project=../../entropy_scaling/julia_env scripts/prepare_data.jl

include(joinpath(@__DIR__, "common.jl"))
using SHA, Dates

sha(path) = bytes2hex(open(sha256, path))

const SAFT = "saft"
const ESF = "entropy_scaling"
const RHO_RUNS = ["LM1_CA1-1bar", "LM1_CA2-1bar"]

# file in data/  =>  (source relative to p03-viscosity, note)
const COPIES = [
    "raw-visc-data.csv" => ("$ESF/CSV/raw-visc-data.csv",
        "Viscosity of LM:CA 1:1 and 1:2 at 0.1 and 5 MPa, 293.15-333.15 K, extracted from raw-visc.xlsx " *
        "(the same workbook as data/viscosity/raw-visc.xlsx, see the check below)"),
    "candidates.csv" => ("$SAFT/CSV/candidates.csv",
        "The SAFT-VR Mie parameter sets (candidates of the analysis folder) and their properties"),
    "candidates_props.csv" => ("$SAFT/CSV/candidates_props.csv",
        "Properties of the parameter sets at the temperatures of Bergua et al. (kappa_T, u, C_p,m, alpha)"),
    "candidates_psat.csv" => ("$SAFT/CSV/candidates_psat.csv",
        "Bubble pressure of LM:CA 1:1 of the parameter sets at the temperatures of Dietz et al."),
    "scan_fits.csv" => ("$SAFT/CSV/scan_fits.csv", "Every fit of the parameter scan (Latin-hypercube starts)"),
    "scan_eval.csv" => ("$SAFT/CSV/scan_eval.csv",
        "Density-equivalent points of the parameter scan with their evaluation (kappa_T, X, eligibility)"),
    "promising.csv" => ("$SAFT/CSV/promising.csv",
        "Promising sets: eligible points within the kappa_T tolerance at every point (scan and refinement)"),
    "refine_runs.csv" => ("$SAFT/CSV/refine_runs.csv", "Steps of the refinement of the choice (continuations)"),
    "parameter_sets.csv" => ("$SAFT/CSV/parameter_sets.csv",
        "The seven groups (parameter sets 0, A, A2, B, C2, D, E) with every criterion of the framework evaluated"),
    "fits_ref_noassoc.csv" => ("$SAFT/CSV/fits_ref_noassoc.csv", "Fits without association: the density tolerance Phi_rho,ref (S_ref in the code), the objective of group 0"),
    "density_tolerance.csv" => ("$SAFT/CSV/density_tolerance.csv",
        "Density tolerance and the uncertainty of the density meter (second tolerance)"),
    "svd_12param.csv" => ("$SAFT/CSV/svd_12param.csv",
        "Singular values of the Jacobian of the density residuals at the density-equivalent 12-parameter fits"),
    "svd_vectors_best.csv" => ("$SAFT/CSV/svd_vectors_best.csv",
        "Right singular vectors of that Jacobian at the density-equivalent 12-parameter fit of lowest objective " *
        "(added 2026-11-23 for Table S7 of the manuscript)"),
    "terms_candidates.csv" => ("$SAFT/CSV/terms_candidates.csv",
        "Contributions of the hard-sphere, dispersion, chain and association terms for each parameter set"),
    "terms_state.csv" => ("$SAFT/CSV/terms_state.csv",
        "Liquid of LM:CA 1:1 at 0.1 MPa for each parameter set: packing fraction, internal pressure, heat capacities"),
    "terms_scan.csv" => ("$SAFT/CSV/terms_scan.csv",
        "Contributions of the terms for the eligible points of the scan and the promising sets, LM:CA 1:1 at 298.15 K " *
        "(added 2026-11-24 for Fig. S3 of the manuscript)"),
    "terms_cp_slope.csv" => ("$SAFT/CSV/terms_cp_slope.csv",
        "Slope of c_p,res of LM:CA 1:1 with temperature, split into the terms, for each parameter set " *
        "(added 2026-11-24 for Section 4.3 of the manuscript)"),
    "saft_run_times.csv" => ("$SAFT/CSV/run_times.csv", "Wall times of the runs of the SAFT-VR Mie folder"),
    "eos_points.csv" => ("$ESF/CSV/eos_points.csv",
        "Liquid of each parameter set at the 36 viscosity points (used to check the density computation here)"),
    "zero_density.csv" => ("$ESF/CSV/zero_density.csv", "Zero-density reference of entropy scaling for each species"),
    "fallback_sensitivity.csv" => ("$ESF/CSV/fallback_sensitivity.csv",
        "Effect of the substitute value of Y0+min (species without a minimum; header only if none)"),
    "es_params.csv" => ("$ESF/CSV/es_params.csv", "Entropy-scaling parameters of each set (full fit and variants)"),
    "es_conditioning.csv" => ("$ESF/CSV/es_conditioning.csv", "Conditioning of the full entropy-scaling fit"),
    "es_points.csv" => ("$ESF/CSV/es_points.csv",
        "Entropy scaling: measured and computed viscosity at the 36 points (fit at 0.1 MPa, prediction at 5 MPa)"),
    "es_curves.csv" => ("$ESF/CSV/es_curves.csv",
        "Entropy scaling: viscosity of each parameter set on a 1 K grid at 0.1 and 5 MPa"),
    "pressure_terms.csv" => ("$ESF/CSV/pressure_terms.csv",
        "Pressure effect on the viscosity: measured, predicted, with calorimetric c_p,res, and its thermodynamic terms"),
    "cv_terms.csv" => ("$ESF/CSV/cv_terms.csv", "Terms of the residual isochoric heat capacity of each set"),
    "vft_fits.csv" => ("$ESF/CSV/vft_fits.csv",
        "VFT correlation of each viscosity run (parameters, AARD, largest deviation)"),
    "cp_res_check.csv" => ("$ESF/CSV/cp_res_check.csv",
        "Calorimetric c_p,res: C_p,m of Bergua et al. minus the ideal-gas C_p of Joback's method"),
    "es_run_times.csv" => ("$ESF/CSV/run_times.csv", "Wall times of the steps of the entropy-scaling folder"),
    "scan_pressure_effect.csv" => ("$ESF/CSV/scan_pressure_effect.csv",
        "Pressure effect that the relation of entropy scaling predicts for the scan fits within the second density " *
        "tolerance, the groups and the promising sets (check across the scan; added 2026-11-24 for Section 4.5 and " *
        "Fig. S7 of the manuscript)"),
    # added 2026-11-30 for manuscript v03 (group 17, reports/2026-11-30-TODO-manuscript-v03-LM-CA.md)
    "terms_cv_assoc.csv" => ("$SAFT/CSV/terms_cv_assoc.csv",
        "C_V of the association term of each parameter set against temperature, isochoric and along 0.1 MPa (v03, the " *
        "maxima of the heat capacity of bond breaking)"),
    "typical_sets.csv" => ("$SAFT/CSV/typical_sets.csv",
        "Sets with chemically typical association: LM with the bonding volume of the alcohols, CA free or with that of COOH " *
        "(v03, task 2.1, saft/tools/typical_assoc.jl)"),
    "cross_rule_sets.csv" => ("$SAFT/CSV/cross_rule_sets.csv",
        "The four sets refitted with the geometric mean of the association energies (v03, task 2.2, saft/tools/cross_rule.jl)"),
    "cross_rule_eval.csv" => ("$SAFT/CSV/cross_rule_eval.csv",
        "Starts 1-1024 of the scan fitted with the geometric mean of the association energies, evaluated (v03, task 2.2)"),
    "class_discrimination.csv" => ("$SAFT/CSV/class_discrimination.csv",
        "Solid-liquid equilibrium of Martins et al., kappa_T against Sas et al. at 5 and 60 MPa and the excess enthalpy, " *
        "for the eligible scan sets and the parameter sets (v03, task 2.4, saft/tools/class_discrimination.jl)"),
    "entropy_terms.csv" => ("$ESF/CSV/entropy_terms.csv",
        "Entropy of the four terms of SAFT-VR Mie and its derivatives at 2.55 MPa (v03, task 2.3, tools/entropy_terms.jl)"),
    "activation_ratio.csv" => ("$ESF/CSV/activation_ratio.csv",
        "E_V/E_p and the density-scaling exponents of the viscosity at each state (v03, task 2.5, tools/activation_ratio.py)"),
    "two_entropy.csv" => ("$ESF/CSV/two_entropy.csv",
        "Scaling with s_res + (w - 1) S_assoc: w fitted to one mixture, the other predicted (v03, task 2.6, tools/two_entropy.py)"),
    "extra_sets_effect.csv" => ("$ESF/CSV/extra_sets_effect.csv",
        "Pressure effect predicted for the sets of tasks 2.1 and 2.2 (v03, tools/extra_sets_effect.jl)"),
    "generality_test.csv" => ("$ESF/generality/generality_test.csv",
        "The relation of entropy scaling applied to reference fluids of the NIST WebBook (v03, task 2.8, generality/generality_test.py)"),
    "stejfa_check.csv" => ("$ESF/CSV/stejfa_check.csv",
        "The calorimetric c_p,res and the effect it predicts, with the ideal-gas C_p of LM from Joback's method and from " *
        "Stejfa et al. (2019) (v03 update, task 2.9, tools/stejfa_check.py)"),
    "stejfa_check_summary.csv" => ("$ESF/CSV/stejfa_check_summary.csv",
        "Summary of the same check: C_p,m of the sets, the slopes of the eligible sets by class, the calorimetric route " *
        "(v03 update, task 2.9, tools/stejfa_check.py)"),
    "cp_curves.csv" => ("$SAFT/CSV/cp_curves.csv",
        "C_p,m against temperature of the four parameter sets and set T, with the data of Bergua et al. (v03, second " *
        "update: Fig. 3a, b; tools/cp_curves.jl)"),
]

function main()
    open_log("prepare_data")
    mkpath(DATA)
    for f in readdir(DATA)                                   # data/ holds only what this script writes
        rm(joinpath(DATA, f))
    end
    prov = DataFrame(file = String[], source = String[], sha256 = String[], bytes = Int[], note = String[])

    # 1. copies, unchanged
    for (dst, (src, note)) in COPIES
        s = joinpath(ROOT, src)
        d = joinpath(DATA, dst)
        cp(s, d; force = true)
        check(read(s) == read(d), "$dst is a byte-for-byte copy of $src")
        push!(prov, (dst, src, sha(d), filesize(d), note))
    end

    # 2. our density: the runs of LM:CA 1:1 and 1:2 of the laboratory file, line by line
    src = "data/density/raw-rho-data.csv"
    lines = readlines(joinpath(ROOT, src))
    keep = [lines[1]]                                        # header: Temperature (°C),Density (...)
    k = 2
    while k <= length(lines)
        name = rstrip(strip(lines[k]), ',')
        if name in RHO_RUNS
            push!(keep, ",", lines[k])
            k += 1
            while k <= length(lines) && !isempty(rstrip(strip(lines[k]), ',')) && !occursin(r"^LM\d", strip(lines[k]))
                push!(keep, lines[k])
                k += 1
            end
        else
            k += 1
        end
    end
    dst = "raw-rho-data.csv"
    open(joinpath(DATA, dst), "w") do io
        foreach(l -> print(io, l, "\n"), keep)
    end
    check(all(l -> l == "," || l in lines, keep), "$dst: every line is a line of $src")
    push!(prov, (dst, src, sha(joinpath(DATA, dst)), filesize(joinpath(DATA, dst)),
                 "Density of LM:CA 1:1 and 1:2 at 0.1 MPa, 293.15-343.15 K: the two runs of the laboratory file, lines copied verbatim"))

    # 3. the two copies of the viscosity workbook are the same file
    x1, x2 = joinpath(ROOT, "data", "viscosity", "raw-visc.xlsx"), joinpath(ROOT, ESF, "raw-visc.xlsx")
    check(sha(x1) == sha(x2), "data/viscosity/raw-visc.xlsx and $ESF/raw-visc.xlsx are identical (SHA-256 $(sha(x1)[1:12])...)")

    # 4. literature densities: data/density/lit_rho_data.jl (values as tabulated, with their sources) -> CSV
    src = "data/density/lit_rho_data.jl"
    m = Module()
    Base.include(m, joinpath(ROOT, src))
    series = Base.invokelatest(getfield, m, :lit)          # bindings of the included file (newer world age)
    sources = Base.invokelatest(getfield, m, :sources)
    lit = DataFrame(source = String[], reference = String[], menthol = String[], mixture = String[], x_LM = Float64[],
                    T_K = Float64[], rho_kg_m3 = Float64[], value_as_tabulated = Float64[], unit = String[],
                    table = String[])
    nexp = 0
    for s in series
        mix = s.run == "LM1_CA1-1bar" ? "1:1" : s.run == "LM1_CA2-1bar" ? "1:2" : error("unexpected run $(s.run)")
        info = sources[s.source].info
        menthol = occursin("DL-menthol", info) ? "DL" : "L"
        f = s.unit == "g/cm3" ? 1000.0 : s.unit == "kg/m3" ? 1.0 : error("unit $(s.unit)")
        for (T, r) in zip(s.T_K, s.rho)
            push!(lit, (s.source, sources[s.source].ref, menthol, mix, XLM[mix], T, r * f, r, s.unit, s.table))
        end
        nexp += length(s.T_K)
    end
    check(nrow(lit) == nexp == 69, "literature densities: $(nrow(lit)) values of $(length(series)) series (expected 69)")
    check(all(850 .< lit.rho_kg_m3 .< 910), "literature densities lie within 850-910 kg/m3 after the unit conversion")
    dst = "literature_density.csv"
    open(joinpath(DATA, dst), "w") do io
        println(io, "# Literature densities of LM:CA 1:1 and 1:2 at 0.1 MPa, converted from $src by prepare_data.jl")
        println(io, "# rho_kg_m3: value_as_tabulated in kg/m3 (g/cm3 x 1000); menthol: L or DL as stated by the paper")
        CSV.write(io, lit; append = true, writeheader = true)
    end
    push!(prov, (dst, src, sha(joinpath(DATA, dst)), filesize(joinpath(DATA, dst)),
                 "Literature densities (Deepika 2022, Bergua 2022, Verma 2021), converted to a table"))

    # 5. the runs of the laboratory files parse as expected
    rho = read_runs(joinpath(DATA, "raw-rho-data.csv"))
    visc = read_runs(joinpath(DATA, "raw-visc-data.csv"))
    check(nrow(rho) == 22 && sort(unique(rho.mixture)) == MIXTURES && all(rho.p_Pa .== P_LOW),
          "density: 22 points of LM:CA 1:1 and 1:2 at 0.1 MPa, $(minimum(rho.T_K))-$(maximum(rho.T_K)) K")
    check(nrow(visc) == 36 && length(unique(visc.run)) == 4 && sort(unique(visc.mixture)) == MIXTURES &&
          sort(unique(visc.p_Pa)) == [P_LOW, P_HIGH],
          "viscosity: 36 points of LM:CA 1:1 and 1:2 at 0.1 and 5 MPa, $(minimum(visc.T_K))-$(maximum(visc.T_K)) K")

    # 6. provenance
    open(joinpath(DATA, "PROVENANCE.csv"), "w") do io
        println(io, "# Inputs of the manuscript figures and blueprint, written by scripts/prepare_data.jl on $(Dates.today()); " *
                    "source paths relative to p03-viscosity")
        CSV.write(io, prov; append = true, writeheader = true)
    end
    say("written: data/PROVENANCE.csv ($(nrow(prov)) files)")
    close_log()
end

main()
