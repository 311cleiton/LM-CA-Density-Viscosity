# Literature viscosity data, included by comp_visc_lit.jl. All at atmospheric pressure (0.1 MPa).
# Sources: Deepika 2022 and Bergua 2022, the most complete datasets for LM:CA 1:1 and 1:2 according to
# PAPERS/Literature-data-for-comparison-LM-CA-and-TBACl-CA.docx. No paper covers LM:CA 1:1.5 or pressures
# above atmospheric.
# Values typed exactly as tabulated in the papers: extracted with tools/lit_extract.jl and checked against
# the papers by tools/verify_comp.jl.
#   run:      the sheet of raw-visc.xlsx that the series is compared with
#   T_K:      temperatures as tabulated (K, given to 0.01 K), ascending
#   visc:     dynamic viscosity as tabulated (mPa·s)
#   visc_res: resolution of the tabulated viscosities (mPa·s)
#   gap:      temperatures in the table without a value
#   note:     how the paper names the mixture (menthol first)

sources = Dict(
    "Deepika 2022" => (
        ref  = "Deepika, Juneja, S., Pandey, S. (2022). Water Miscibility, Surface Tension, Density, and Dynamic Viscosity of Hydrophobic Deep Eutectic Solvents Composed of Capric Acid, Menthol, and Thymol. J. Chem. Eng. Data 67, 3400–3413. doi.org/10.1021/acs.jced.2c00495",
        info = "Values from Table 9 (η in mPa·s, T in K). Anton Paar AMVn rolling-ball microviscometer; L(−)-menthol 99.5 % (ACROS Organics) and n-decanoic acid ≥ 98.0 % (Sigma-Aldrich); water content not reported.",
        unc  = "u(T) = 0.05 K; ur(η) = 0.02 mPa·s, as printed (Table 9 footnote)"),
    "Bergua 2022" => (
        ref  = "Bergua, F. et al. (2022). L-menthol-based eutectic solvents: Characterization and application in the removal of drugs from water. J. Mol. Liq. 352, 118754. doi.org/10.1016/j.molliq.2022.118754",
        info = "Values from SI Table S10 (η in mPa·s, T in K). η = ρ·ν, with ν from an Ubbelohde capillary viscometer (Schott-Geräte AVS-440); L-menthol (> 0.99) and decanoic acid (> 0.98) from Sigma-Aldrich; water content not reported.",
        unc  = "u(T) = 0.01 K; Uc(ν) = 1 % (k = 2) (SI Table S1)"),
)

lit = [
    (run = "LM1_CA1-1bar", source = "Deepika 2022", table = "Table 9, Men:DA 0.50:0.50", gap = "",
     note = "Men:DA 0.50:0.50 (mole-fraction ratio)",
     T_K  = [293.15, 298.15, 303.15, 313.15, 323.15, 333.15, 343.15, 353.15, 363.15],
     visc = [20.41, 15.92, 12.81, 8.54, 6.00, 4.41, 3.47, 2.70, 2.18], visc_res = 0.01),
    (run = "LM1_CA1-1bar", source = "Bergua 2022", table = "SI Table S10, [Men:Dec] (1:1)", gap = "",
     note = "[Men:Dec] (1:1) (mole ratio)",
     T_K  = [290.65, 293.15, 295.65, 298.15, 300.65, 303.15, 305.65, 308.15, 310.65, 313.15,
             315.65, 318.15, 320.65, 323.15, 325.65, 328.15, 330.65, 333.15, 335.65, 338.15],
     visc = [22.904, 20.126, 17.802, 15.814, 14.112, 12.642, 11.390, 10.263, 9.308, 8.436,
             7.680, 7.023, 6.438, 5.926, 5.469, 5.054, 4.681, 4.349, 4.053, 3.784], visc_res = 0.001),
    (run = "LM1_CA2-1bar", source = "Deepika 2022", table = "Table 9, Men:DA 0.33:0.67", gap = "no value at 293.15 K (n.d.: the mixture crystallizes)",
     note = "Men:DA 0.33:0.67 (mole-fraction ratio)",
     T_K  = [298.15, 303.15, 313.15, 323.15, 333.15, 343.15, 353.15, 363.15],
     visc = [12.71, 10.47, 7.45, 5.45, 4.14, 3.24, 2.68, 2.24], visc_res = 0.01),
    (run = "LM1_CA2-1bar", source = "Bergua 2022", table = "SI Table S10, [Men:Dec] (1:2)", gap = "no viscosity at 338.15 K",
     note = "[Men:Dec] (1:2) (mole ratio)",
     T_K  = [295.65, 298.15, 300.65, 303.15, 305.65, 308.15, 310.65, 313.15, 315.65,
             318.15, 320.65, 323.15, 325.65, 328.15, 330.65, 333.15, 335.65],
     visc = [14.108, 12.757, 11.547, 10.501, 9.579, 8.759, 8.028, 7.383, 6.805,
             6.283, 5.823, 5.409, 5.033, 4.693, 4.393, 4.113, 3.857], visc_res = 0.001),
]
