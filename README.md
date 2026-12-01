# FerriteMaterialFitter

Parameter identification for material models from time-series reference data
using the Finite Element Method. The Fitter reads a self-describing `.xlsx`
workbook, builds the corresponding FEM problem, runs forward simulations for
each declared reference data, and minimizes the mismatch against the reference
output by driving [Optim.jl](https://github.com/JuliaNLSolvers/Optim.jl) or
[BlackBoxOptim.jl](https://github.com/robertfeldt/BlackBoxOptim.jl) over the
declared material parameters.

The FEM assembly, Newton loop, and constitutive-model interface are provided by
[FerriteSolidMechanics.jl](https://github.com/LukasLaubert/FerriteSolidMechanics.jl),
which is built on top of [Ferrite.jl](https://github.com/Ferrite-FEM/Ferrite.jl).

The reference data, the optimization setup, and the material model
description all live in the same `.xlsx` workbook that drives a run – one
sheet per reference data set, with `INPUT` / `TARGET` markers in the second row
declaring which column drives the simulation and which column the Fitter
tries to match.

## Installation

`FerriteMaterialFitter` is not (yet) in the Julia General registry, so
`Pkg.add("FerriteMaterialFitter")` will not work. Install it as a local
path-dependency:

```julia
using Pkg
Pkg.develop(path = "/absolute/path/to/FerriteMaterialFitter")
# FerriteSolidMechanics has the same status; also add it as a path-dep:
Pkg.develop(path = "/absolute/path/to/FerriteSolidMechanics")
```

After this, `using FerriteMaterialFitter` works in any project that depends
on those paths. The companion packages
[`FerriteSolidMechanics`](https://github.com/LukasLaubert/FerriteSolidMechanics.jl)
and the upstream [`Ferrite`](https://github.com/Ferrite-FEM/Ferrite.jl)
library will be resolved automatically.

## Quick start

A run script typically looks like this (see
`projects/LinearElasticTest/run_linearElasticOptim.jl`):

```julia
using Pkg; Pkg.activate(joinpath(@__DIR__, "..", ".."))
using FerriteMaterialFitter

xlsx_path = joinpath(@__DIR__, "LinearElasticData.xlsx")

run_optimization(xlsx_path)
# run_optimization(xlsx_path; mode="test")  # single run with the 'start' parameter values
# run_optimization(xlsx_path; mode="best")  # rerun with the best parameters from a previous optimization
```

The xlsx file is the Fitter's input: it contains the optimization setup, the
material model and parameter bounds, and any number of reference data,
each on its own sheet. Reference data is auto-discovered by scanning every
sheet in the workbook.

The `mode` keyword controls execution:

| `mode`        | Effect                                                        |
|---------------|---------------------------------------------------------------|
| (default)     | Full optimization loop                                        |
| `"test"`, `"init"`, `"start"`, `"single"` | Single run with the `start` (initial) parameter values |
| `"upper"`, `"max"`     | Single run with the upper-bound parameter values       |
| `"lower"`, `"min"`     | Single run with the lower-bound parameter values       |
| `"best"`      | Run with the best parameters found in any previous run       |
| `<named set>` | If the material sheet defines named parameter sets, use one   |

## Workbook structure

The workbook has three kinds of sheets; the Fitter recognizes them by content,
not by name. See `projects/LinearElasticTest/LinearElasticData.xlsx` for a
worked example that covers tension under `Force`, `Disp`, `Strain` control and
several shear variants.

### 1. `config` sheet

The global configuration. Four columns: `Setting | Value | Description |
Tab-overwritable`. Recognized settings include the optimization engine
(`method` ∈ `ParticleSwarm`, `NelderMead`, `BlackBoxOptim`; `max_iterations`,
`swarm_size`), the output options (`save_plots`, `save_csv`, `save_vtk`,
`vtk_mode ∈ {full, final}`, etc.), the Newton and adaptive time-stepping
controls (`newton_max_iters`, `newton_tol`, `min_timestep`, `max_halvings`,
`timestep_increase_factor`, …), and the default specimen geometry
(`dimensions`, `num_elements`, `interpolation_order`).

The `Tab-overwritable` flag (`true`/`false`) controls whether an individual
reference data sheet can override that setting locally.

### 2. Material sheet

One sheet per material model. The sheet name must match a known material
(`Hooke`, `NeoHooke`, `VEPD_Detrez_AD`, `VEVP_Zhao_AD`, `VEVP_Mustafa_AD`;
case- and punctuation-insensitive). Eight columns: `ID | Parameters | Lower
bound | Initial value | Upper bound | Type | Formula | Notes`. Each row is
one material parameter; the Fitter uses the lower/initial/upper bounds as
the optimization search space.

The `Type` column controls how each parameter behaves:

- `default` (typical) – the parameter is optimized between the lower and
  upper bounds.
- `fixed` – held at the initial value for every simulation (useful for
  known quantities that should stay constant during the fit).
- `set by` – derived from the `Formula` column, an arithmetic expression
  in terms of other parameters on the same sheet (e.g. `tau2 = tau1/10`).

Any header beyond the eight canonical columns is treated as a *named
parameter set*: each cell in that column is a value for the row's
parameter, and you can ask the Fitter to run a single simulation at that
set by passing `mode = "<set name>"` to `run_optimization`. Parameters
that are not part of the material model's `known_parameters` may be
added freely; any name not referenced in a `Formula` is reported as
"unnecessary" and ignored, so the workbook can carry scratch or
reference columns without breaking a run.

For the full column-by-column reference and every accepted alias, see
[`docs/load_cases.md`](docs/load_cases.md).

### 3. Reference data sheets

Every other sheet is treated as one reference data set. The first row is the column
headers (e.g. `Time`, `Force_X`, `Disp_X`); the second row carries the role
markers `INPUT` (column that drives the simulation) and `TARGET` (column the
Fitter tries to match). Rows below the headers contain the time series.

A column header of the form `<Quantity>_<Direction>` (e.g. `Disp_X`, `Force_XZ`,
`Stress_Y`, `simple Shear XZ`) is parsed automatically:

- Quantity ∈ {`Disp`, `Strain`, `Force`, `Stress`} sets the simulation control.
- Direction (`X`, `Y`, `Z`, `XY`, `XZ`, `YZ`) sets the load direction and
  distinguishes normal vs shear loading.
- The optional prefix `simple` in a shear header marks a "true" simple-shear
  loading and steers the boundary handling on the support face.

The Fitter also recognizes the workbook keyword `boundary_handling` (values
`minimal_anchor` (default) or `full_clamp`) on either the `config` sheet or
locally on a reference data sheet. This controls whether the support face is
mostly free in the load direction with only minimal corner anchors
(`minimal_anchor`, a cantilever-style setup) or fully clamped in every
direction (`full_clamp`).

## Supported material models

| Material           | Class             | Sheet name         |
|--------------------|-------------------|--------------------|
| `Hooke`            | Linear elastic    | `Hooke`            |
| `NeoHooke`         | Hyperelastic      | `NeoHooke`         |
| `VEPD_Detrez_AD`   | Viscoelastic-plastic damage | `VEPD_Detrez_AD` |
| `VEVP_Zhao_AD`     | Viscoelastic-viscoplastic     | `VEVP_Zhao_AD`     |
| `VEVP_Mustafa_AD`  | Viscoelastic-viscoplastic     | `VEVP_Mustafa_AD`  |

The material is built automatically from the material sheet by the Fitter; no
custom Julia code is required for the bundled models. For custom models, supply
a `material_builder` function (see below).

## Public API

Exported by `FerriteMaterialFitter`:

- `run_optimization(xlsx_path; mode="")` – entry point. Loads the workbook,
  builds and runs every reference data set, and (unless `mode` requests otherwise)
  drives the optimizer.
- `load_config(xlsx_path)` – parse the workbook into a config dict; useful for
  programmatic workflows.
- `default_build_fe_setup` – the default FEM setup builder. The signature is
  `(exp_name, exp_config, global_model_config) -> (grid, dh, cv, ch, …)` and
  matches the contract expected by `run_simulation`. Replace it to plug in
  custom geometry, boundary conditions, or element types.
- `load_experiments_for_config(config_path, config, state)` – auto-discover
  reference data sheets and parse them into per-reference-data dicts.
- `interpolate_series(source_time, source_values, query_time)` – linear
  interpolation onto a query time grid (used by the data loader).
- `compute_experiment_error(sim_time, sim_output, exp_config)` – total error
  across all targets of one reference data set, including the value-error and (when
  `slope_error_factor > 0`) the slope-error terms.

Re-exported from `FerriteSolidMechanics` for convenience:

- `AbstractMaterial`, `AbstractMaterialState`, `NoState`
- `is_linear`, `create_state`, `update_state!`, `deformation_gradient`
- `Hooke`, `Hooke2D`, `NeoHooke`, `Linearelasticity`, `Hyperelasticity`
- `VEPDDetrez`, `VEVPZhaoAT`, `VEVPZhaoAD`, `VEVPMustafaAD`

## Supplying a custom material builder

If you are using a material that is not in the bundled registry, pass your own
`material_builder` to `run_optimization`. The builder receives a `Dict` of
parameter name → value (already populated from the material sheet) and must
return an `AbstractMaterial` instance compatible with `FerriteSolidMechanics`:

```julia
using FerriteSolidMechanics
my_builder(p::Dict) = MyMaterial(p["k1"], p["k2"], p["n"])

run_optimization(xlsx_path; material_builder = my_builder)
```

If a material sheet in the workbook is auto-recognized, its built-in builder
is used and the `material_builder` argument is ignored.

## Output

The Fitter writes results into a timestamped subdirectory next to the
workbook (`results_<kind>_<start>_<end>/`). Depending on the `config` sheet
options, this contains:

- `Progress.log` – human-readable trace of the run.
- `history.csv` – per-iteration error and parameter values.
- `best_parameters.toml` – the best parameters found (TOML).
- `*.png` – comparison plots (reference data vs. simulation) when `save_plots` is
  on.
- `*.csv` – per-reference-data simulation traces (inputs, targets, sim values,
  mismatch).
- `*.pvd` / `*.vtu` – ParaView field dumps (stress, strain, displacement) when
  `save_vtk` is on; `vtk_mode = "full"` keeps every step, `"final"` keeps the
  last step only.

A Ctrl+C during the optimization gracefully stops the loop and exports the
best-so-far results. In multithreaded runs (`julia -t ...`) Ctrl+C delivery is
unreliable at the language level and can kill the process instead; the robust
alternative is the stop file: create a file named `STOP` inside the run's
results directory (the path is printed at startup) and the run ends through
the same graceful best-so-far export. The flag is removed automatically once
the run has finalized.

## Project layout

This repository ships with several pre-prepared projects in `projects/`. Each
project is a self-contained xlsx plus a small `run_*.jl` driver. To start a
new fit, copy any project directory, replace the xlsx with your own data, and
edit the config / material / reference data sheets to match your setup.

| Project                              | Material         | Demonstrates                                  |
|--------------------------------------|------------------|-----------------------------------------------|
| `LinearElasticTest`                  | Hooke            | Tension under `Force`/`Disp`/`Strain` and four shear variants |
| `DGEBA+DETDA_VEPDDetrez`             | VEPD_Detrez_AD   | Viscoelastic-plastic-damage fit to epoxy data |
| `DGEBA+DETDA_VEPDDetrez_TriTetTest`  | VEPD_Detrez_AD   | Same model on a Tri/Tet mesh                  |
| `VEVPZhaoTest`                       | VEVP_Zhao_AD     | Viscoelastic-viscoplastic fit to polystyrene data |

## Author

Lukas Laubert – Friedrich-Alexander-Universität Erlangen-Nürnberg.

## License

MIT – see [LICENSE](LICENSE).