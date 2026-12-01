# LM-CA-Density-Viscosity

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Julia 1.12](https://img.shields.io/badge/Julia-1.12-9558B2.svg)](https://julialang.org)

Julia and Python scripts of a manuscript on the density and viscosity of L-menthol (LM) + capric acid (decanoic acid, CA)
mixtures, LM:CA 1:1 and 1:2, measured at 0.1 and 5 MPa and modeled with SAFT-VR Mie and entropy scaling.

> **The data and the results are not in this repository yet.** They will be added when the article is published,
> with its reference and an archived release. Until then, the scripts show how each result is computed. They do not
> run on their own, since they read the data files and the results of the earlier steps.

## What the scripts do

- **Data** (`data/`): our densities and viscosities at 0.1 MPa compared with literature data, at the temperatures
  they share.
- **SAFT-VR Mie** (`saft/`): LM + CA as a binary mixture in Clapeyron.jl. The 12 parameters are fitted to our
  densities of the two mixtures. A scan of free fits from Latin hypercube starts maps the parameter sets that reproduce
  the densities equally well, and these sets are compared on the isothermal compressibility derived from the speed of
  sound data of Bergua et al. (2022). Other scripts give the contributions of the terms of SAFT-VR Mie and check the
  calculations. The scripts added for the third version of the manuscript (v03) fit parameter sets with association
  parameters typical of the chemical family and with the geometric mean of the association energies, compare the
  classes of association with literature data that the fits do not use (solid-liquid equilibrium, isothermal
  compressibility up to 60 MPa), and compute the molar heat capacity against temperature.
- **Entropy scaling** (`entropy_scaling/`): for each parameter set, entropy scaling (EntropyScaling.jl) is fitted to
  the viscosity at 0.1 MPa and predicts the viscosity at 5 MPa. Other scripts analyze the predicted effect of pressure
  and check the calculations. The scripts added for v03 split the residual entropy into the terms of SAFT-VR Mie,
  compute the ratio of the isochoric to the isobaric activation energy of the viscosity and the density-scaling
  exponents, test a weight on the entropy of the bonds, and apply the relation of entropy scaling to reference fluids of
  the NIST Chemistry WebBook.
- **Figures** (`manuscript/figures/scripts/`): the figures of the article and of its Supporting Information (PyPlot).

Each script describes itself in its first lines, with the command that runs it.

## Layout

| Folder | Scripts |
|---|---|
| `data/density/` | `read_rho_data.jl` (reader of the data file), `lit_rho_data.jl` (literature densities, typed from the papers), `aard_rho_lit_v1.jl` (comparison); `tools/`: extraction of the literature values from the papers, and a check |
| `data/viscosity/` | `lit_visc_data.jl` (literature viscosities), `comp_visc_lit.jl` (comparison); `tools/`: extraction and check |
| `saft/` | `bin_common.jl` (the model), `bin_eval.jl` (properties of a parameter set), `PE_bin_density.jl`, `PE_bin_scan.jl`, `eval_scan.jl`, `choose_bin.jl`, `psat_check.jl`; `tools/`: data extraction, density tolerances, parameter table, contributions of the terms, checks; for v03, `typical_assoc.jl` (typical association), `cross_rule.jl` (geometric mean of the association energies), `extract_sas.py` and `class_discrimination.jl` (literature data that the fits do not use), `cp_curves.jl` (molar heat capacity against temperature) |
| `entropy_scaling/` | `es_bin_common.jl` (entropy scaling for the binary), `ES_inputs.jl`, `ES_fit.jl`, `ES_curves.jl`, `ES_theory.jl`, `run_all.sh`; `tools/`: data import, check across the scan, sensitivity, checks; for v03, `entropy_terms.jl` (entropy of the terms), `activation_ratio.py` (activation energies and density-scaling exponents), `two_entropy.py` (weight on the entropy of the bonds), `extra_sets_effect.jl` (effect of pressure for the sets of v03); `generality/`: reference fluids of the NIST Chemistry WebBook; `tools/stejfa_check.py`, which repeats the calorimetric route with the ideal-gas heat capacity of menthol of Štejfa et al. (2019), comes with the data |
| `manuscript/figures/scripts/` | `prepare_data.jl` (copies the inputs into `manuscript/figures/data/`), `model_density.jl`, `make_figures.jl`, one script per figure, and `fig_v03.jl` (the figures that v03 adds or merges); `fig_toc.jl`, which draws the graphic of the table of contents and which `make_figures.jl` includes, comes with the data |

## Requirements

- Julia 1.12 (the runs used 1.12.6). The environments are `saft/julia_env` and `entropy_scaling/julia_env`, with the
  same packages, and `xlsx_env` in four folders, with XLSX.jl to read the Excel files of the data.
- The package versions of the runs: Clapeyron.jl 0.6.29 (a development copy, as stated in the article),
  EntropyScaling.jl 0.4.1, ForwardDiff.jl 1.4.7, CSV.jl 0.10.16, DataFrames.jl 1.8.2, DataInterpolations.jl 9.0.2,
  GLM.jl 1.9.5, Metaheuristics.jl 3.5.0, PyCall.jl 1.96.4, PyPlot.jl 2.11.6, Cairo.jl 1.1.1, Format.jl 1.3.7,
  LaTeXStrings.jl 1.4.0, NativeFileDialog.jl 0.2.1 and XLSX.jl 0.13.2. The Manifest files are not included, since they
  point to the local copy of Clapeyron.jl.
- The figure scripts ran in another environment of the authors, with the same versions except ForwardDiff.jl 1.4.1.
  `entropy_scaling/julia_env` has all their packages.
- Python 3, standard library only, for the Python scripts (`saft/tools/run_times.py`, `entropy_scaling/tools/*.py`
  and `entropy_scaling/generality/*.py`), except `saft/tools/extract_sas.py`, which also needs python-docx.
- `pdftotext` (Poppler, included in Git for Windows), for the scripts that read the papers. The papers and their
  Supporting Information are not included.
- Internet access for `entropy_scaling/generality/webbook_fetch.py`, which downloads the properties of the reference
  fluids from the NIST Chemistry WebBook. The downloaded files are not included.

## Order of the runs

1. `data/density` and `data/viscosity`, from each folder: `julia aard_rho_lit_v1.jl` and `julia comp_visc_lit.jl`.
2. `saft/`, from that folder:

   | Step | Command |
   |---|---|
   | Bergua et al. (2022) | `julia tools/extract_bergua.jl` |
   | Dietz et al. (2019) | `julia tools/extract_dietz.jl` |
   | Our viscosity | `julia --project=xlsx_env tools/extract_visc.jl` |
   | Sample check | `julia tools/sample_check.jl` |
   | Ideal-gas heat capacity (Joback) | `julia --project=julia_env tools/joback_cpig.jl` |
   | Checks of the model | `julia -t 8 --project=julia_env tools/check_binary_model.jl` |
   | Density-only fits | `julia -t 8 --project=julia_env PE_bin_density.jl` |
   | Density tolerances | `julia --project=julia_env tools/density_tolerance.jl` |
   | Scan | `julia -t 8 --project=julia_env PE_bin_scan.jl 4096 200 CSV/scan_fits.csv 7` |
   | Evaluation of the scan | `julia -t 8 --project=julia_env eval_scan.jl` |
   | Choice of the parameter sets | `julia -t 8 --project=julia_env choose_bin.jl` |
   | Parameter table | `julia -t 8 --project=julia_env tools/parameter_sets.jl` |
   | Search without association | `julia -t 8 --project=julia_env tools/refine_noassoc.jl` |
   | Vapor pressure | `julia -t 8 --project=julia_env psat_check.jl` |
   | Rows of the Clapeyron.jl database | `julia tools/store_candidates.jl` |
   | Verification | `julia -t 8 --project=julia_env tools/verify_bin.jl` |
   | Stability along the refinement | `julia -t 8 --project=julia_env tools/refine_stability.jl` |
   | Contributions of the terms | `julia -t 8 --project=julia_env tools/term_contributions.jl` |
   | Sas et al. (2021) (v03) | `python -I tools/extract_sas.py` |
   | Typical association (v03) | `julia -t 8 --project=julia_env tools/typical_assoc.jl 256 200 6` |
   | Geometric mean of the association energies (v03) | `julia -t 8 --project=julia_env tools/cross_rule.jl 1024 200` |
   | Classes against literature data (v03) | `julia -t 8 --project=julia_env tools/class_discrimination.jl` |
   | Molar heat capacity against temperature (v03) | `julia --project=julia_env tools/cp_curves.jl` |
   | Computer | `julia --project=julia_env tools/machine_info.jl` |
   | Run times | `python -I tools/run_times.py` |

3. `entropy_scaling/`, from that folder, after `../saft/tools/parameter_sets.jl`: `sh run_all.sh` (Git Bash on
   Windows). It runs every step in order and records the wall time of each. The steps added for v03 are not in
   `run_all.sh` and run after it, from the same folder:

   | Step | Command |
   |---|---|
   | Activation energies and density-scaling exponents | `python -I tools/activation_ratio.py` |
   | Entropy of the terms | `julia --project=julia_env tools/entropy_terms.jl` |
   | Weight on the entropy of the bonds | `python -I tools/two_entropy.py` |
   | Effect of pressure for the sets of v03, after `../saft/tools/typical_assoc.jl` and `../saft/tools/cross_rule.jl` | `julia --project=julia_env tools/extra_sets_effect.jl` |
   | Reference fluids | `python -I generality/webbook_fetch.py`, then `python -I generality/generality_test.py` |
4. The figures, from `manuscript/figures/`: `julia --project=../../entropy_scaling/julia_env scripts/prepare_data.jl`,
   then `scripts/model_density.jl`, then `scripts/make_figures.jl`.

## Notes

- The comments of the scripts refer to the plans of the work (files `reports/…`, tasks, groups and decisions), which
  are not part of this repository. `v02` and `v03` are versions of the manuscript; the figure scripts of v02 stay
  unchanged, and `fig_v03.jl` draws the figures that v03 adds or merges.
- `tools/store_candidates.jl` writes the parameter sets into the database of the local copy of Clapeyron.jl.

## Acknowledgements

Funding, software and the assistance of Claude Code: see [acknowledgements.md](acknowledgements.md).

## License

MIT, see [LICENSE](LICENSE).

## Citation

The reference of the article will be added here when it is published.
