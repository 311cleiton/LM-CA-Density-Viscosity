# Literature density data, included by aard_rho_lit_v1.jl.
# All at atmospheric pressure (0.1 MPa). LM:CA = menthol + capric acid (decanoic acid, DA or Dec in the papers).
# Three papers in PAPERS/LM tabulate LM:CA densities at several temperatures: Deepika 2022 and Bergua 2022
# (1:1 and 1:2) and Verma 2021 (1:1).
# T in K and density as tabulated in the papers, in the unit given by `unit`: extracted with
# tools/lit_extract_rho.jl and checked against the papers by tools/verify_aard_rho.jl.
#   run:  the run in raw-rho-data.csv that the dataset is compared with
#   gap:  temperatures that the table lists without a value

sources = Dict(
    "Deepika 2022" => (
        ref  = "Deepika, Juneja, S., Pandey, S. (2022). J. Chem. Eng. Data 67, 3400-3413. doi.org/10.1021/acs.jced.2c00495",
        info = "Values from Table 5, in g·cm⁻³ to 3 decimals. Mettler Toledo DE45 DeltaRange density meter, u(ρ) = 0.001 g·cm⁻³; L(−)-menthol (ACROS Organics, 99.5 %) and n-decanoic acid (Sigma-Aldrich, ≥ 98.0 %); water content not reported."),
    "Bergua 2022" => (
        ref  = "Bergua, F. et al. (2022). J. Mol. Liq. 352, 118754. doi.org/10.1016/j.molliq.2022.118754",
        info = "Values from SI Table S10, in kg·m⁻³ to 2 decimals. Anton Paar DSA 5000 oscillating U-tube density meter, Uc(ρ) = 0.05 kg·m⁻³ (k = 2); L-menthol (> 0.99) and decanoic acid (> 0.98) from Sigma-Aldrich; water content not reported."),
    "Verma 2021" => (
        ref  = "Verma, R. et al. (2021). Fluid Phase Equilib. 533, 112949. doi.org/10.1016/j.fluid.2021.112949",
        info = "Values from SI Table S1, in g·cm⁻³ to 4 decimals. Anton Paar DMA 4500 M density meter, u(ρ) = 0.0002 g·cm⁻³ (SI Table S1; the article gives 0.001 g·cm⁻³); DL-menthol (≥ 95 %, Sigma-Aldrich) and decanoic acid (≥ 98 %, Tokyo Chemical Industry), molar ratio 1:1."),
)

lit = [
    (run = "LM1_CA1-1bar", source = "Deepika 2022", table = "Table 5, Men:DA 0.50:0.50", unit = "g/cm3", gap = "",
     T_K = [293.15, 298.15, 303.15, 313.15, 323.15, 333.15, 343.15, 353.15, 363.15],
     rho = [0.900, 0.896, 0.894, 0.885, 0.879, 0.873, 0.869, 0.863, 0.857]),
    (run = "LM1_CA1-1bar", source = "Bergua 2022", table = "SI Table S10, [Men:Dec] (1:1)", unit = "kg/m3", gap = "",
     T_K = [290.65, 293.15, 295.65, 298.15, 300.65, 303.15, 305.65, 308.15, 310.65, 313.15,
            315.65, 318.15, 320.65, 323.15, 325.65, 328.15, 330.65, 333.15, 335.65, 338.15],
     rho = [901.56, 899.74, 897.90, 896.06, 894.22, 892.38, 890.54, 888.70, 886.86, 885.01,
            883.17, 881.31, 879.46, 877.61, 875.75, 873.88, 872.01, 870.14, 868.26, 866.37]),
    (run = "LM1_CA1-1bar", source = "Verma 2021", table = "SI Table S1, DL-menthol:decanoic acid 1:1", unit = "g/cm3", gap = "",
     T_K = [293.15, 298.15, 303.15, 308.15, 313.15, 318.15, 323.15, 328.15, 333.15, 338.15, 343.15, 348.15, 353.15, 358.15],
     rho = [0.9001, 0.8964, 0.8928, 0.8890, 0.8853, 0.8816, 0.8778, 0.8741, 0.8703, 0.8665, 0.8627, 0.8589, 0.8551, 0.8509]),
    (run = "LM1_CA2-1bar", source = "Deepika 2022", table = "Table 5, Men:DA 0.33:0.67", unit = "g/cm3", gap = "no value at 293.15 K (n.d.: the mixture crystallizes)",
     T_K = [298.15, 303.15, 313.15, 323.15, 333.15, 343.15, 353.15, 363.15],
     rho = [0.896, 0.893, 0.885, 0.878, 0.873, 0.868, 0.863, 0.857]),
    (run = "LM1_CA2-1bar", source = "Bergua 2022", table = "SI Table S10, [Men:Dec] (1:2)", unit = "kg/m3", gap = "",
     T_K = [295.65, 298.15, 300.65, 303.15, 305.65, 308.15, 310.65, 313.15, 315.65,
            318.15, 320.65, 323.15, 325.65, 328.15, 330.65, 333.15, 335.65, 338.15],
     rho = [897.99, 896.15, 894.29, 892.43, 890.57, 888.71, 886.84, 884.98, 883.11,
            881.24, 879.37, 877.50, 875.63, 873.75, 871.88, 870.00, 868.12, 866.26]),
]

# Papers in PAPERS/LM that were checked but not used, and why
not_used = [
    "Dietz 2019 (SI)"  => "No density data: the SI reports vapor pressures (Table S.3) and viscosities (Table S.4) only, and the article none either",
    "Choe & Song 2025" => "LM:CA 1:1 at 298.15, 313.15 and 323.15 K only (Table 3)",
    "González 2020"    => "LM:CA 1:1, dried and water-saturated samples; the values above 313.15 K come from a linear fit, not from measurements (SI Table S2)",
]

# Notes on the compositions without literature data
lit_notes = [
    "No paper in PAPERS/LM reports LM:CA 1:1.5. Men:DA 0.60:0.40 in Deepika 2022 is LM:CA 1.5:1, the menthol-rich mirror of 1:1.5, not the same mixture.",
]
