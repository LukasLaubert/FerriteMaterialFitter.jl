# FerriteMaterialFitter.jl

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.24836082-blue.svg)](https://doi.org/10.5281/zenodo.24836082)
[![CI](https://github.com/LukasLaubert/FerriteMaterialFitter.jl/actions/workflows/ci.yml/badge.svg)](https://github.com/LukasLaubert/FerriteMaterialFitter.jl/actions/workflows/ci.yml)
[![Documentation](https://img.shields.io/badge/Documentation-guide-blue.svg)](docs/load_cases.md)
[![Julia](https://img.shields.io/badge/Julia-1.10%2B-9558B2.svg)](https://julialang.org/)
[![License](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

FerriteMaterialFitter.jl identifies material parameters for [FerriteSolidMechanics.jl](https://github.com/LukasLaubert/FerriteSolidMechanics.jl) constitutive models from time series reference data using the Finite Element Method via [Ferrite.jl](https://github.com/Ferrite-FEM/Ferrite.jl) or an optional single quadrature point solver for homogeneous normal and simple shear tests.
[Optim.jl](https://github.com/JuliaNLSolvers/Optim.jl) or [BlackBoxOptim.jl](https://github.com/robertfeldt/BlackBoxOptim.jl) algorithms run the calibration.
All user input is provided in a single `.xlsx` workbook containing the settings, material parameters, and reference data; simulation setup, optimization, and output export are handled automatically.

## Installation

Neither `FerriteMaterialFitter` nor `FerriteSolidMechanics` is in the Julia General registry yet.
Install both packages from GitHub:

```julia
using Pkg
Pkg.add(url = "https://github.com/LukasLaubert/FerriteSolidMechanics.jl")
Pkg.add(url = "https://github.com/LukasLaubert/FerriteMaterialFitter.jl")
```

For local development checkouts, use `Pkg.develop(path = "/absolute/path/to/...")` for both repositories instead.

## Quick start

A run script looks like `projects/PolystyreneMD_VEVPZhao2021_example/run_PS_VEVPZhao2021.jl`:

```julia
using Pkg; Pkg.activate(joinpath(@__DIR__, "..", ".."))
using FerriteMaterialFitter

xlsx_path = joinpath(@__DIR__, "params+data_PS_VEVPZhao2021.xlsx")

run_optimization(xlsx_path)
# run_optimization(xlsx_path; mode="test")  # single run with Initial value parameters
# run_optimization(xlsx_path; mode="best")  # rerun with the lowest error parameters found
```

The `mode` keyword selects what to run:

| `mode` | Behavior |
|---|---|
| `""` (default) | Run parameter optimization |
| `"test"` | Single simulation with the `Initial value` parameters |
| `"lower"` | Single simulation at the lower bounds |
| `"upper"` | Single simulation at the upper bounds |
| `"best"` | Single simulation using the previous `best_parameters.toml` / `intermediate_best.toml` with the lowest stored error value |
| `"best_rescore"` | Re-scores previous runs' saved simulation CSVs using the current workbook's factors and error settings and executes a run with the resulting best |
| `"best_rerun"` | Re-simulates each unique previous best-candidate parameter set under the current workbook settings and exports the one with the lowest newly computed error (recommended if input, target, or simulation settings changed) |
| `<named set>` | Single simulation using a parameter set column named in row 1 on the material model sheet |

## Setting up a new project

1. Copy and (re)name the sample folder `projects/PolystyreneMD_VEVPZhao2021_example/` and its files `params+data_PS_VEVPZhao2021.xlsx` and `run_PS_VEVPZhao2021.jl`.
2. Rename the material model sheet in the `.xlsx` file to your target model name and fill in parameter bounds, initial values, types (`default`, `fixed`, or `set by`), and optional formulas.
3. Replace the experiment sheets with your own data (`Time`, `INPUT`, and `TARGET` columns, plus optional `Enforce`, `Factor`, and `Slope factor` weighting columns) and update the global settings in the `config` sheet.
4. Run `run_optimization(xlsx_path; mode="test")` first to check parsed settings, units, and boundary conditions, then run `run_optimization(xlsx_path)` for a full optimization.

## Workbook overview

Each `.xlsx` workbook contains three kinds of sheets.
Sheets whose names start with `_` are ignored.

- The `config` sheet sets global optimizer options, time stepping, Newton tolerances, geometry, solver mode, and output flags.
- One material model sheet, named after a supported model (for example `Hooke` or `VEVP_Zhao2021_AD`), defines the parameter bounds and handling:
  - `Lower bound`, `Initial value`, and `Upper bound` set the search range and starting point.
  - `Type` controls parameter roles: `default` optimizes the parameter within its bounds, `fixed` holds it constant at `Initial value`, and `set by` computes it from an expression in `Formula` referencing other parameters on the sheet (see [Material model sheet](docs/load_cases.md#material-model-sheet)).
  - Extra columns beyond the standard header fields define named parameter sets that you can run directly with `mode = "<column name>"`.
- All remaining sheets define reference data, using row 1 for column headers (`Time`, `Disp_Z`, `Shear_XY`, etc.) and row 2 for `INPUT` / `TARGET` markers.
  Optional `Factor` and `Slope factor` columns weight or exclude individual data points and their slopes, while an optional `Enforce` column forces exact simulation timestamps (for example at load peaks or unloading corners).

See [docs/load_cases.md](docs/load_cases.md) for all config settings, header rules, load cases, error weighting, enforced time points, and extension hooks.

## Supported material models

In addition to [custom material models](docs/load_cases.md#custom-material-models-and-geometries), the following built-in models from [FerriteSolidMechanics.jl](https://github.com/LukasLaubert/FerriteSolidMechanics.jl) are supported for both 3D and 2D calibration (see the [FerriteSolidMechanics model overview](https://lukaslaubert.github.io/FerriteSolidMechanics.jl/stable/models/) for formulations and parameter definitions):

| Model / sheet name | Class |
|---|---|
| `Hooke` | Linear elastic |
| `NeoHooke` | Hyperelastic |
| `ArrudaBoyce` | Hyperelastic |
| `MooneyRivlin` | Hyperelastic |
| `Ogden` | Hyperelastic |
| `J2Plasticity` | Elastoplastic |
| `VEPD_Detrez2010` | Viscoelastic-plastic-damage |
| `VEVP_Zhao2021_AD` | Viscoelastic-viscoplastic |
| `VEVP_Zhao2021_AT` | Viscoelastic-viscoplastic |
| `VEVP_MOAMMM` | Viscoelastic-viscoplastic |

## Outputs and stopping a run

Results are written to `results_<kind>_<start>_<end>/` next to the workbook.
Depending on your output settings, that folder contains a run log (`.log`), an optimization history table (`.csv`), the lowest error parameter set (`.toml`), comparison `.png` plots, per-experiment `.csv` result tables, and `.pvd`/`.vtu` ParaView files.

Pressing Ctrl+C during an optimization stops the optimization loop and writes the results for the parameters yielding the lowest error found so far.

## Example project

The `projects/PolystyreneMD_VEVPZhao2021_example/` folder provides a sample calibration (`params+data_PS_VEVPZhao2021.xlsx` and `run_PS_VEVPZhao2021.jl`) fitting `VEVP_Zhao2021_AD` to polystyrene molecular dynamics tension (`Stress_XX`, Poisson ratio `Poisson_X`) and shear (`Stress_XZ`) data across three strain rates.

## License

MIT License, Copyright (c) 2026 Lukas Laubert.
See [LICENSE](LICENSE).
