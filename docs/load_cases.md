# Reference data, settings, parameters, and load cases

A `.xlsx` workbook holds all global settings, material parameters, and time series reference data for a run.
`projects/PolystyreneMD_VEVPZhao2021_example/params+data_PS_VEVPZhao2021.xlsx` is a complete example fitting `VEVP_Zhao2021_AD` to polystyrene molecular dynamics tension and shear data across three strain rates.

## Workbook sheets

| Sheet kind | How it is identified | Example |
|---|---|---|
| Global config | Sheet named `config` (case-insensitive) | `config` |
| Material | Sheet name matches a supported `FerriteSolidMechanics` model name | `Hooke`, `Ogden`, `VEVP_Zhao2021_AD` |
| Experiment | Any other non-empty sheet | `ten_001`, `shr_001` |

Sheets whose names start with `_` are ignored, so you can keep notes or inactive tabs in the same file.

## Config sheet

The `config` sheet uses two required columns (`Setting | Value`) plus optional documentation columns (`Description | Options`).
Any simulation, geometry, or per-experiment output setting can also be overridden locally on an experiment sheet; global run-wide settings cannot (see [Experiment overrides](#experiment-overrides)).

| Setting | Default | Purpose |
|---|---|---|
| `method` | `ParticleSwarm` | Optimization algorithm (`ParticleSwarm`, `NelderMead`, `BlackBoxOptim`, `Fminbox`) |
| `max_iterations` | `20` | Optimization budget (see note below) |
| `pop_size` | `16` | Swarm or population size (`ParticleSwarm` and `BlackBoxOptim`) |
| `seed` | `0` | Random seed for stochastic optimizers (`0` leaves sampling unseeded) |
| `save_plots` | `true` | Write `.png` comparison plots against time (for the final best result, and on intermediate snapshots when `save_best_every > 0`) |
| `save_input_plots` | `true` | Write `.png` response plots against input (for the final best result, and on intermediate snapshots when `save_best_every > 0`) |
| `save_csv` | `true` | Write per-experiment `.csv` result tables (for the final best result, and on intermediate snapshots when `save_best_every > 0`) |
| `include_targets_in_csv` | `true` | Include reference target columns in CSV output |
| `include_inputs_in_csv` | `true` | Include input driver column in CSV output |
| `include_mismatch_in_csv` | `true` | Include mismatch columns (simulation minus reference) in CSV output |
| `save_vtk` | `true` | Write ParaView `.vtu`/`.pvd` field files (for the final best result only; never on intermediate snapshots; QP runs perform one final FE pass) |
| `vtk_mode` | `final` | `final` saves the last time step of the best parameter run as a single `.vtu`; `full` saves all time steps of the best parameter run as `.vtu` files in `vtu_<sheet>/` plus a `.pvd` time series collection |
| `save_best_every` | `0` | Evaluation interval for saving intermediate snapshots (`intermediate_best.toml` plus enabled PNG/CSV files, skipping VTU/PVD) whenever a new lowest error is found (`0` disables snapshots) |
| `preview_plot_every` | `0` | Evaluation interval for displaying a live interactive plot window (`0` disables preview plots) |
| `error_factor` | `1.0` | Multiplier applied to each experiment's total error (see [Weighting and excluding data points](#weighting-and-excluding-data-points-via-factor-and-slope-factor)) |
| `slope_error_factor` | `0.0` | Weight on the normalized slope error when `Slope factor` columns are present (`0` disables; see [Weighting and excluding data points](#weighting-and-excluding-data-points-via-factor-and-slope-factor)) |
| `penalty_value` | `1e9` | Fallback error assigned when a simulation fails or exceeds `max_sim_steps` |
| `poisson_eps` | `1e-12` | Minimum axial strain magnitude for evaluating Poisson ratios (smaller strains yield `NaN`; see [Experiment sheets](#experiment-sheets)) |
| `solver` | `fe` | Simulation solver (`fe`, `qp`, or `qp_checked`; see [Solver mode](#solver-mode)) |
| `num_simsteps` | `12` | Target number of uniform time steps across the time span (sets default step size; see [Time stepping and interpolation](#time-stepping-and-interpolation)) |
| `start_timestep` | `nothing` | Initial time step size (`nothing` uses `total_time / num_simsteps`) |
| `max_timestep` | `nothing` | Maximum allowed time step size (`nothing` uses `total_time / num_simsteps`) |
| `min_timestep` | `1e-6` | Minimum allowed time step size before declaring failure |
| `max_halvings` | `12` | Maximum consecutive step halvings before declaring a time step failed |
| `max_sim_steps` | `max(1000, 25*num_simsteps, 5*n_enforced)` | Maximum total number of time steps performed before aborting with `penalty_value` |
| `timestep_increase_factor` | `1.1` | Time step growth multiplier applied after converged time steps |
| `adaptive_timestep` | `true` | Enable automatic step halving on failure and (re)growth on convergence |
| `newton_max_iters` | `25` | Maximum Newton-Raphson iterations allowed per time step |
| `newton_tol` | `1e-6` | Relative Newton-Raphson residual convergence tolerance |
| `dimensions` | `1 x 1 x 1` | Specimen box size along X, Y, Z (`0` on an axis activates 2D mode on the remaining two axes; see [2D mode and lateral contraction](#2d-mode-and-lateral-contraction)) |
| `num_elements` | `1 x 1 x 1` | Mesh subdivisions along X, Y, Z (`0` drops an axis to 2D while keeping `dimensions` thickness; see [2D mode and lateral contraction](#2d-mode-and-lateral-contraction)) |
| `element_type` | `hypercube` | Mesh element shape (`hypercube`: quadrilateral in 2D / hexahedral in 3D; `simplex`: triangular in 2D / tetrahedral in 3D) |
| `interpolation_order` | `1` | Finite element polynomial interpolation order (`1` = linear, `2` = quadratic) |
| `boundary_handling` | `minimal_anchor` | Support face constraint mode (`minimal_anchor` or `full_clamp`; see [Boundary handling](#boundary-handling)) |
| `allow_lateral_contraction` | `true` | Global default setting `_x`, `_y`, and `_z` lateral contraction flags (see [2D mode and lateral contraction](#2d-mode-and-lateral-contraction)) |
| `allow_lateral_contraction_x/_y/_z` | `true` | Per-axis lateral contraction flags (override the global flag; see [2D mode and lateral contraction](#2d-mode-and-lateral-contraction)) |
| `plane_stress` | `true` | Use 2D plane stress when `true` (blank falls back to `plane_strain` or dropped axis contraction flag; see [2D mode and lateral contraction](#2d-mode-and-lateral-contraction)) |
| `plane_strain` | `false` | Use 2D plane strain when `true` (used only when `plane_stress` is blank; see [2D mode and lateral contraction](#2d-mode-and-lateral-contraction)) |

In `max_iterations`, `ParticleSwarm` counts generations, `BlackBoxOptim` counts evaluations, and `NelderMead`/`Fminbox` count inner iterations (`Fminbox` outer iterations are capped at `min(10, max(1, max_iterations))`).

### Boundary handling

Values for the `boundary_handling` setting:

- `minimal_anchor` (default) constrains the support face along the loading direction and adds minimal corner anchors to prevent rigid body motion, respecting the `allow_lateral_contraction_*` flags (note: this yields a homogeneous stress and strain state for uniaxial and simple shear tests).
- `full_clamp` fixes all displacement components on the support face and translates the loaded face rigidly, suppressing lateral contraction at both ends (note: mainly relevant for multi-element meshes modeling specimens bonded or clamped to stiff platens, not for homogeneous material point data).

### Solver mode

Values for the `solver` setting:

- `fe` (default) runs the full Finite Element model for each objective evaluation.
- `qp` runs a single quadrature point solver without a mesh for homogeneous 3D `normal` and `simple_shear` load cases (unsupported cases fall back to FE with a warning) (note that for `simple_shear` on a multi-element mesh, FE has traction-free side faces, so its result differs from homogeneous QP).
- `qp_checked` validates `qp` against a full `fe` reference run before optimization starts (at the `Initial value` parameters) by comparing interpolated target curves at 25%, 50%, 75%, and 100% of the simulation time within `rtol = 1e-3`.
Any experiment that disagrees or fails falls back to `fe` for the rest of the run.
After optimization finishes, `qp_checked` runs the same `qp`-vs-`fe` comparison once more at the best-fit parameters and warns if the two diverge.

When `save_vtk` is `true` for a QP experiment, one FE pass is automatically performed at the final best parameters (at the end of an optimization, on Ctrl+C, or in single-evaluation modes) so VTU files are still written.

### 2D mode and lateral contraction

Setting any entry of `dimensions` or `num_elements` to `0` activates 2D mode on the remaining two axes.
If `num_elements` has `0` while `dimensions` specifies a positive length on that axis, that length is set as the physical specimen thickness.
Plane stress vs. plane strain is selected by `plane_stress`/`plane_strain`, or else by `allow_lateral_contraction_*` on the dropped axis (`true` gives plane stress, `false` gives plane strain).
2D simulations always run with the FE solver (even when `solver` is set to `qp` or `qp_checked`).
Check your chosen model for 2D plane stress support (unsupported combinations error at startup).

### Experiment overrides

An experiment sheet can include a `Setting | Value` header anywhere on the sheet to set settings different from `config`; this can override any supported runtime, geometry, or per-experiment output setting locally (for example `boundary_handling`, `allow_lateral_contraction_*`, `solver`, `newton_tol`, `error_factor`, or geometry).
Global run-wide settings (`method`, `max_iterations`, `pop_size`, `seed`, `save_best_every`, `penalty_value`, `save_plots`, `save_input_plots`, `preview_plot_every`) are global-only (via `config` sheet).

## Material model sheet

The material model sheet uses eight columns: `ID | Parameters | Lower bound | Initial value | Upper bound | Type | Formula | Notes`.

Allowed values in the `Type` column:

- `default` optimizes the parameter between `Lower bound` and `Upper bound` (blank bounds default to `0.0` and `9_999_999.0`; a blank `Initial value` defaults to `(Lower bound + Upper bound) / 2` only when both bounds are given explicitly).
- `fixed` holds the parameter constant at `Initial value`.
- `set by` computes the parameter from an arithmetic expression in the `Formula` column using other parameters on the same sheet (for example `tau2 = tau1 / 10`); parameters using `set by` are therefore no design variables but depend on the expression defined in the `Formula` cell.

Any extra column beyond those eight defines a named parameter set that you can evaluate via `run_optimization(xlsx_path; mode="<column header name>")`.

### Indexed parameters for branch and Ogden models

Models that accept a variable number of branches or terms take numbered parameter groups starting at `1` with no fixed upper limit: `VEPD_Detrez2010` takes Maxwell pairs `G1`/`tau1`, `G2`/`tau2`, ..., `VEVP_MOAMMM` takes `KK1`/`k1`/`GG1`/`g1`, `KK2`/`k2`/`GG2`/`g2`, ..., and `Ogden` takes either scalar `mu`/`alpha`/`kappa` or term pairs `mu1`/`alpha1`, `mu2`/`alpha2`, ... with `kappa`.

## Experiment sheets

Besides the `config` and material model sheet, every other sheet in the `.xlsx` not starting with `_` contains reference data:
Row 1 contains column headers, row 2 marks `INPUT` or `TARGET`, and rows 3 onward hold the data.
One column named `Time` supplies timestamps.
Headers follow `<Quantity>_<Direction>`:

| Quantity token | Role as `INPUT` | Role as `TARGET` |
|---|---|---|
| `Disp` | Prescribed face displacement | Net loaded face displacement (or lateral contraction) |
| `Strain` | Engineering axial strain ($\varepsilon = \Delta L / L_0$, applied as $\varepsilon L_0$) for normal directions (`X`, `Y`, `Z`); engineering shear strain ($\gamma = 2\varepsilon_{ij}$, applied as $\gamma L_0$) for shear directions (`XY`, `XZ`, `YZ`) | Volume-averaged engineering strain ($\mathrm{sym}(\nabla u)$): axial $\varepsilon$ for normal directions; engineering shear $\gamma = 2\varepsilon_{ij}$ for shear directions (exported VTU fields keep tensorial $\varepsilon_{ij}$) |
| `Force` | Total force applied to the loaded face | Reaction force on the loaded face |
| `Stress` | True (Cauchy) stress (referenced to the deformed face area in finite strain) | True (Cauchy) stress averaged over the deformed volume |
| `NominalStress` | Engineering (nominal / first Piola-Kirchhoff, PK1) stress referenced to initial area $A_0$ | Engineering (nominal / PK1) stress averaged over the reference volume |

Match `NominalStress` by writing `Nominal`, `Engineering`, or `PK1` alongside `Stress` (for example `Nominal Stress X` or `PK1 XX`).
Directions `X`, `Y`, `Z` select normal loading; `XY`, `XZ`, `YZ` select shear.
Shear `Strain` inputs (or any shear header containing `simple`) run simple shear (loaded and support faces remain parallel); `Disp`, `Force`, and `Stress` shear inputs without `simple` run cantilever-style shear (clamped base face, loaded face free to rotate).

For Poisson ratio targets, use column headers such as `poisson_xy` or `nu_xy` (first letter axial, second is lateral) to evaluate $-\varepsilon_{\text{lateral}} / \varepsilon_{\text{axial}}$ from engineering strains, or a single-letter header such as `poisson_x` to average the two perpendicular lateral strains (for `_x` as $-\tfrac{1}{2}(\varepsilon_{yy} + \varepsilon_{zz}) / \varepsilon_{xx}$).
Lateral contraction must be allowed on the measured axes, and steps whose axial strain magnitude is below `poisson_eps` from `config` are skipped automatically (alternatively, you can also exclude near-zero strain rows at the start via `Factor = 0`; see [Weighting and excluding data points](#weighting-and-excluding-data-points-via-factor-and-slope-factor)).

Reaction forces use the positive-tension convention (positive under tension, negative under compression).

### Time stepping and interpolation

The simulation does not run at every timestamp listed on an experiment sheet: it advances on its own time grid set by `num_simsteps` (plus `start_timestep`, `max_timestep`, and adaptive step halving), always evaluating the first nonzero timestamp and the final active timestamp.
At each simulation time $t$, the prescribed `INPUT` is linearly interpolated from the sheet's `Time` and `INPUT` columns, so a larger time step simply steps across intermediate reference rows.

However, to force the solver to land exactly on specific timestamps (for example sharp load peaks, unloading reversals, or hold corners), add an optional column anywhere in the sheet with `Enforce` in the header and mark the corresponding rows with `true` or `1` (blank, `false`, or `0` leaves them unconstrained; this is the default behavior described in the prior sentences).
Evaluations of enforced timestamps do not shrink the adaptive step size afterwards.

For error evaluation, each simulated `TARGET` curve $y^{\text{sim}}(t)$ is linearly interpolated back onto the active reference timestamps $t_i$ (those with nonzero `Factor` or `Slope factor`; see [Weighting and excluding data points](#weighting-and-excluding-data-points-via-factor-and-slope-factor)).
If the final rows of all targets are excluded (`Factor = 0` or blank), the simulation stops at the last active timestamp.

### Weighting and excluding data points via `Factor` and `Slope factor`

Each target's error $\epsilon$ combines the RMS-normalized simulation-to-reference value mismatch and a time derivative (slope) mismatch, scaled by `error_factor` ($w_{\text{err}}$):

$$
\epsilon = w_{\text{err}} \left[
\frac{1}{N_{\text{val}}} \sum_{i} \left[ f_i \, \frac{y^{\text{sim}}(t_i) - y^{\text{ref}}(t_i)}{\operatorname{RMS}(y^{\text{ref}})} \right]^2
+ w_{\text{slope}} \, \frac{1}{N_{\text{slope}}} \sum_{j} \left[ s_j \, \frac{\dot{y}^{\text{sim}}(t_j) - \dot{y}^{\text{ref}}(t_j)}{\operatorname{RMS}(\dot{y}^{\text{ref}})} \right]^2
\right]
$$

where $y^{\text{sim}}$ and $y^{\text{ref}}$ are the simulated and reference target values evaluated at reference timestamps $t_i$ and $t_j$, $\dot{y} = \mathrm{d}y/\mathrm{d}t$ denotes their central difference time derivatives, $\operatorname{RMS}(\cdot)$ is the root mean square of the reference series (ignoring blank/`NaN` entries), $w_{\text{slope}}$ is `slope_error_factor`, and $f_i$ (`Factor`) and $s_j$ (`Slope factor`) are the individual weighting factors for each reference data row.
The first sum averages over the $N_{\text{val}}$ reference rows with nonzero `Factor`, and the second averages over the $N_{\text{slope}}$ interior reference rows (excluding the first and last row, where a central difference is undefined) with nonzero `Slope factor`.

Setting `Factor` ($f_i$; default = 1) and/or `Slope factor` ($s_j$; default = 0) is fully optional.
Define them by adding columns with these headers immediately to the **left** of a `TARGET` column (in either order) to control individual time points:

- Positive weights scale a point's contribution relative to other points in the same target curve.
- Setting `Factor` to `0` or leaving the cell blank excludes that time point from the value error (the simulation run itself is not affected).
- `Slope factor` scales the local slope term when `slope_error_factor > 0` (when no `Slope factor` column is given, no slope error is evaluated for that target).

## Custom material models and geometries

To fit a custom constitutive model from `FerriteSolidMechanics`, pass a builder function `my_builder(p::Dict) -> AbstractMaterial` as the second positional argument:

```julia
using FerriteMaterialFitter

my_builder(p::Dict) = MyMaterial(p["k1"], p["k2"])
run_optimization(xlsx_path, my_builder)
```

When passing `my_builder`, the workbook's material model sheet can have any name as long as it uses the standard parameter table columns (see [Material model sheet](#material-model-sheet)).
To make a custom model directly available by sheet name without passing `my_builder`, register it in `MATERIAL_MODEL_REGISTRY` in `src/ConfigParser.jl`.

To replace the default box mesh and boundary conditions, pass a custom setup builder as the third positional argument (`run_optimization(xlsx_path, nothing, my_setup_builder)`) matching the signature and return tuple of `default_build_fe_setup` in `src/DefaultFESetup.jl`.