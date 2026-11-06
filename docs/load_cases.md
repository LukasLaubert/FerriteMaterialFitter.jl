# Workbook schema and load-case conventions

This document describes how `FerriteMaterialFitter` reads a `.xlsx` workbook
end-to-end. It is the authoritative reference for the column conventions and
keywords the Fitter auto-recognizes. The canonical worked example is
`projects/LinearElasticTest/LinearElasticData.xlsx`; every convention below
is exercised there.

---

## Workbook layout

A workbook has three kinds of sheets, distinguished by content (not by name):

| Sheet kind | How it is identified | Example sheet name |
|------------|----------------------|--------------------|
| Global config | sheet named `config` (case-insensitive) | `config` |
| Material     | sheet name matches a key or `display_name` in `MATERIAL_MODEL_REGISTRY` | `Hooke`, `VEPD_Detrez_AD` |
| Experiment   | any other non-empty sheet that is not prefixed with `_` | `TensionForce`, `ShearSimpleXZ_xFree` |

Sheets whose names start with `_` are silently ignored. This is the
recommended way to keep notes, scratch data, or alternative experiment
definitions in the workbook without confusing the Fitter.

---

## `config` sheet

Four columns: `Setting | Value | Description | Tab-overwritable`.

| Column | Purpose |
|--------|---------|
| `Setting`  | Canonical key, e.g. `method`, `max_iterations`, `dimensions` |
| `Value`    | The value the Fitter should use; the type is parsed from the cell |
| `Description` | Free-form text, ignored by the Fitter but rendered back to the user |
| `Tab-overwritable` | `true`/`false`: whether an experiment sheet may override this setting locally |

Recognized canonical keys (with their accepted aliases) live in
`src/ConfigParser.jl:CONFIG_KEY_ALIASES`. The most common ones:

| Canonical key | Aliases | Default |
|---------------|---------|---------|
| `method` | `optimization_method`, `optimizer`, `optimization method` | `ParticleSwarm` |
| `max_iterations` | `max_iter`, `iterations`, `max iterations` | `20` (PSO/BlackBoxOptim: generations; NelderMead/Fminbox: Optim iterations) |
| `pop_size` | `population_size`, `swarm_size`, `particles`, `population` | `16` |
| `num_simsteps` | `num_steps`, `simulation_steps`, `number of simulation steps` | `12` |
| `start_timestep` | `initial_timestep`, `initial_dt` | `nothing` |
| `max_timestep` | `maximum_timestep`, `max_dt` | `nothing` |
| `min_timestep` | `minimum_timestep`, `min_dt` | `1e-6` |
| `max_halvings` | `max_substep_halvings`, `max dt halvings` | `12` |
| `max_sim_steps` | `max_simsteps`, `step_budget`, `max steps` | `max(1000, 25 * num_simsteps)` |
| `timestep_increase_factor` | `dt_increase_factor`, `timestep growth factor` | `1.1` |
| `solver` | `solver_mode`, `simulation_mode`, `driver` | `fe` |
| `newton_max_iters` | `newton_iterations` | `25` |
| `newton_tol` | `newton_tolerance` | `1e-6` |
| `error_factor` | `value_error_factor`, `global_error_factor` | `1.0` |
| `slope_error_factor` | `lambda`, `global_slope_error_factor` | `0.0` |
| `penalty_value` | `penalty`, `penalty_error` | `1e9` (failed sims; deterministic +1..1e3 nudge by eval id, no RNG) |
| `seed` | `random_seed`, `rng_seed` | `0` (`0` = nondeterministic; nonzero seeds the global RNG for PSO/BlackBoxOptim sampling) |
| `force_sign` | `force sign`, `reaction_sign` | `-1.0` (flip to `+1.0` if your reference uses the internal `-R_int` sign) |
| `poisson_eps` | `poisson epsilon`, `poisson_tol` | `1e-12` (axial strains below this give NaN Poisson, i.e. auto-masked; mask early steps with factor 0) |
| `dimensions` | `size`, `specimen_dimensions` | `[1.0, 1.0, 1.0]` |
| `num_elements` | `nels`, `elements`, `mesh_elements` | `[1, 1, 1]` |
| `interpolation_order` | `element_order`, `order` | `1` |
| `element_type` | `cell_type`, `element_family`, `mesh_type` | `hypercube` |
| `boundary_handling` | `bc_mode`, `boundary mode`, `boundary_mode` | `minimal_anchor` |
| `allow_lateral_contraction` | `lateral_contraction`, `free_lateral` | `true` (sets all three axes) |
| `allow_lateral_contraction_x/_y/_z` | `lateral_contraction_x/y/z`, `free_lateral_x/y/z` | `true` |
| `plane_stress` | `plane stress` | `true` (sets both `is_plane_stress` and `is_plane_strain`) |
| `plane_strain` | `plane strain` | `false` |
| `save_plots` | `plots` | `true` |
| `save_csv` | `csv` | `true` |
| `save_vtk` | `vtk` | `true` |
| `vtk_mode` | `vtk mode` | `final` (use `full` for every-step PVD history) |

`method` must be one of `ParticleSwarm`, `NelderMead`, `BlackBoxOptim`,
`Fminbox`. Unknown methods raise a hard error.

### `boundary_handling` keyword

The keyword controls how the support face of the loaded specimen is
constrained. Two values are recognized; the parser also accepts many aliases
(see `parse_boundary_handling` in `src/ConfigParser.jl`):

| Value | Aliases | What it does |
|-------|---------|--------------|
| `minimal_anchor` | `minimal`, `anchor`, `anchors`, `pointwise`, `point`, `points`, `nodal`, `node`, `nodes` | **Load-path grip plus determinate anchors**: the support face carries only the physical grip of the load case — a normal-direction roller for `normal` (all controls, including Force/Stress), roller + tangential grip for `simple_shear` (the "bottom plate"), and a full base clamp for `shear` (end shear is defined by its clamped base). Lateral contraction stays free everywhere it physically is, and the remaining rigid-body modes are removed by a minimal set of corner anchors that carry zero load. A homogeneous load case therefore produces the theoretically homogeneous stress state (zero lateral stress in uniaxial tension, exactly affine deformation). This is the mechanics-standard treatment for material-parameter calibration and the default. |
| `full_clamp` | `full`, `legacy`, `clamp`, `clamped`, `face`, `faces`, `fullface`, `fullside` | **Statically indeterminate** legacy support: the support face is fully clamped in every direction (and the loaded face translated rigidly). Clamping suppresses lateral contraction at the face, which introduces spurious lateral stress / Poisson "locking" in a boundary layer near the clamp. Use it only when the physical test really glued or clamped the specimen face and that structural effect is part of the data. |

`minimal_anchor` is the default: for calibrating material parameters from
nominally homogeneous tests it is the correct choice, because the clamping
artifact of `full_clamp` would otherwise be fitted into the material
parameters. Choose `full_clamp` deliberately, per experiment, when the
boundary-layer effect is genuinely present in the measured data. Under
Force/Stress control the total load is distributed over the loaded face with
consistent (area-weighted, `∫N dΓ`) nodal forces, so a uniform traction is
reproduced exactly on any mesh and element order. The same
option can be set per-experiment by adding a `boundary_handling` key on the
experiment sheet's local config block (the config sheet's
`Tab-overwritable` column controls whether per-experiment overrides are
allowed for a given key).

For perfectly homogeneous load cases there is also a way to sidestep the
boundary-condition question entirely: the single-material-point solver
(`solver = qp`, next section) imposes the exact target state with no
boundary at all.

### `solver` keyword

| Value | Aliases | What it does |
|-------|---------|--------------|
| `fe` | (default) | Full finite-element simulation of the specimen. |
| `qp` | `pointwise`, `point`, `material_point`, `homogeneous`, `0d` | Homogeneous single-material-point driver: for a uniaxial (`normal`) load case on the built-in box setup, the constitutive model is driven at one quadrature point and the lateral/mixed stress-strain control is solved locally — no grid, assembly, or global solve per objective evaluation. No FE cross-checks are run; you assert the load case is homogeneous. |
| `qp_checked` | `qp_check`, `checked`, `qp_validated`, `validated`, `qp_fe` | Same single-point driver, but cross-validated against full FE twice: at startup per experiment at the start parameters (a mismatch silently falls that experiment back to FE, `calibrate_qp_solver!`), and once more at the final best-fit parameters (a mismatch is loudly reported, `final_check_qp_solver`). |

The QP path reports the same output measures as the FE path (Cauchy stress,
small symmetric-gradient strain, nominal reaction force), so results are
directly comparable. Both QP modes are hard-gated: they only engage for 3D
`normal` load cases on the default box setup — anything else falls back to
FE with a warning. QP experiments produce no VTK field output (a material
point has no mesh). Use `qp_checked` unless the startup FE reference runs
are themselves prohibitively expensive.

### `max_sim_steps` budget

Upper bound on the number of *accepted* adaptive timesteps per simulation
(default `max(1000, 25 * num_simsteps)`). During optimization, pathological
parameter candidates can make the adaptive timestep collapse and the
simulation grind through millions of tiny steps; the budget converts that
into a fast penalty so the optimizer moves on. Raise it only if a
legitimate simulation really needs more resolved steps than the default
allows.

### Lateral-contraction flags

The four flags `allow_lateral_contraction`, `allow_lateral_contraction_x`,
`allow_lateral_contraction_y`, `allow_lateral_contraction_z` independently
gate whether each face of the specimen is free to contract. The global
`allow_lateral_contraction` (default `true`) is a convenience that
broadcasts to all three axes; per-axis flags take precedence when both are
set.

In **2D** mode the dropped axis is treated specially: if its
`allow_lateral_contraction_*` flag is `true`, the Fitter assumes plane
stress; if `false`, plane strain. The `plane_stress` / `plane_strain` config
keys can override this directly.

---

## Material sheet

One sheet per material model. The sheet name must match a known material
(case- and punctuation-insensitive); the supported ones (current registry)
are:

| Sheet name | `display_name` | Class |
|------------|----------------|-------|
| `Hooke` | `Hooke` | Linear elastic |
| `NeoHooke` | `NeoHooke` | Hyperelastic |
| `VEPD_Detrez_AD` | `VEPD_Detrez_AD` | Viscoelastic-plastic-damage |
| `VEVP_Zhao_AD` | `VEVP_Zhao_AD` | Viscoelastic-viscoplastic |
| `VEVP_Mustafa_AD` | `VEVP_Mustafa_AD` | Viscoelastic-viscoplastic |

`src/ConfigParser.jl:MATERIAL_MODEL_REGISTRY` is the source of truth.

Eight columns: `ID | Parameters | Lower bound | Initial value | Upper bound
| Type | Formula | Notes`.

| Column | Purpose |
|--------|---------|
| `ID` | Optimizer ID (auto-incremented if blank) |
| `Parameters` | Parameter name; the Fitter lowercases and trims it |
| `Lower bound` / `Upper bound` | Optimization search range (default `[0.0, 9_999_999.0]`) |
| `Initial value` | Optimizer start point; if blank, `(min + max) / 2` |
| `Type` | `default` (optimized), `fixed` (constant), `set by` (derived from a formula) |
| `Formula` | An expression in terms of other parameter names, e.g. `1/tau` (only for `set by` rows) |
| `Notes` | Free text, ignored |
| Any other column header | A *named parameter set* (see below) |

### Named parameter sets

Any header in the material sheet that is not one of the canonical eight is
treated as the name of a *named parameter set*. A named set is a column of
values for the row's parameter; you can refer to one by passing
`mode = "<set name>"` to `run_optimization`, and the Fitter will evaluate a
single simulation at that set of values (useful for quick
"what does parameter combination X predict?" runs).

---

## Experiment sheets

Every other sheet is treated as one experiment. The first row is the column
headers (e.g. `Time`, `Force_X`, `Disp_X`); the second row carries the role
markers `INPUT` (column that drives the simulation) and `TARGET` (column the
Fitter tries to match). Rows below the headers contain the time series.

### Header parsing

A column header of the form `<Quantity>_<Direction>` (e.g. `Disp_X`,
`Force_XZ`, `Stress_Y`, `simple Shear XZ`) is parsed automatically. The
parser is tolerant of whitespace, case, and an optional `simple` prefix on
shear headers.

| Token | Meaning |
|-------|---------|
| Quantity ∈ {`Disp`, `Strain`, `Force`, `Stress`} | Sets the simulation control (`control` field on the experiment) |
| `Disp`    | Displacement control: the input is a displacement; the target is the reaction force |
| `Strain`  | Strain control: the input is a strain (interpreted as `eps * L0`); the target is the reaction force |
| `Force`   | Force control: the input is a total force; the target is the resulting displacement |
| `Stress`  | Stress control: the input is a stress (interpreted as `sigma * A0`); the target is the resulting displacement |
| Direction ∈ {`X`, `Y`, `Z`} (normal) or {`XY`, `XZ`, `YZ`} (shear) | Sets the load direction |
| Prefix `simple` (shear only) | Marks a "true" simple-shear loading and steers the boundary handling on the support face |

`load_case` is derived from the combination of `Quantity` and `Direction`:

| Input | Direction | `load_case` |
|-------|-----------|-------------|
| `Disp_X` / `Force_X` / `Strain_X` / `Stress_X` | normal | `normal` |
| `Disp_XY` / `Force_XY` / ... | shear with the `simple` prefix | `simple_shear` |
| `Disp_XY` / `Force_XY` / ... | shear without the `simple` prefix | `shear` |

(The "structural end-shear" `shear` case is the legacy clamped-base-plate
setup; `simple_shear` is the textbook idealization.)

### `control` field

The experiment's `control` value is set to the input's `Quantity` token
exactly as parsed (`Disp`, `Strain`, `Force`, or `Stress`; case-preserving).
This is the string the simulation runner compares against to decide which
constraint to apply (`if control == "Disp"` etc.). Make sure it is one of
those four capitalized values; lowercase is silently treated as "Disp"
fallback and the load will not be applied.

### Error metric

Per TARGET: `mean((factor * (sim - ref) / rms(ref))^2)`, plus an optional slope term scaled by the global `slope_error_factor`. The experiment total is multiplied by the global `error_factor`. Each TARGET is therefore self-normalized (forces, strains and Poisson ratios count equally); use per-column `factor` to re-balance. Blank/zero `factor` cells mask that step; masked steps are listed as INFO at parse time.

### Poisson TARGETs (`poisson_xy`, `nu_xy`, …)

A `Poisson`/`nu`/`transverse` TARGET with a two-letter direction (first = axial, second = lateral) fits the per-step ratio `sim_poisson = -strain_lateral / strain_axial` against reference ratios computed the same way.
A single-letter direction (e.g. `poisson_x`) uses the mean of both transverse strains as lateral, which matches the pair form for isotropic materials and averages the anisotropy otherwise.
INPUT drives the axial direction (e.g. `Strain_X` + TARGET `poisson_xy`); lateral faces must be free (`allow_lateral_contraction`).
Works in FE and QP drivers.
Mask `axial ≈ 0` steps with `factor 0`.

### `force_sign` convention

The Fitter captures the residual vector BEFORE `Ferrite.apply_zero!` so
that, for displacement-controlled tests, the entries at the loaded face are
the internal reaction force. With Ferrite's assembly sign
(`assemble!(..., -re_local)`) the reaction at the loaded face is `+F` for a
tensile test, and the Fitter multiplies by `force_sign = -1.0` by default
to report the user-facing reaction (positive = tension).

Override by setting `force_sign = +1.0` in the experiment's `Runtime` block
or via the per-experiment config override if you already use the
`-R_int` sign convention.

---

## Per-experiment config block

Some experiment sheets can override global config settings. The
`Tab-overwritable` column in the `config` sheet gates which keys are
overrideable; if an experiment has its own `Setting | Value` table (anywhere
in the sheet, typically at the bottom), those rows are merged onto the
`Runtime` block for that experiment.

Per-experiment overrides are most commonly used for:

- `boundary_handling`: pick `minimal_anchor` for one shear test and
  `full_clamp` for another.
- `allow_lateral_contraction_x/_y/_z`: e.g. lock a particular face to mimic
  a plane-strain or plane-stress condition.
- `newton_tol` / `newton_max_iters`: tighten convergence for a particularly
  delicate test.
