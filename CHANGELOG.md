# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.1.0] - 2026-12-04

Initial public release of `FerriteMaterialFitter.jl`:

- Calibration of 3D and 2D constitutive models from `FerriteSolidMechanics.jl` configured through a single Excel (`.xlsx`) workbook, using `Optim.jl` (`ParticleSwarm`, `NelderMead`, `Fminbox`) and `BlackBoxOptim.jl` optimization algorithms.
- Support for normal and shear loading via workbook input/target column headers (`Disp`, `Strain`, `Force`, `Stress` for true Cauchy stress, `NominalStress` for engineering/PK1 stress, and `Poisson` targets), row-wise reference data weighting and exclusion (`Factor` and `Slope factor` columns), enforced simulation timestamps (`Enforce` column), parameter relations (`set by` formulas), and named parameter sets.
- Adaptive finite element and single quadrature point (`qp`, `qp_checked`) solvers for homogeneous normal and simple shear tests, joint scanning and re-evaluation of best parameter sets across earlier runs (`mode = "best"`, `"best_rescore"`, `"best_rerun"`), per-experiment CSV result tables, PNG plots, and ParaView VTU/PVD export.

[Unreleased]: https://github.com/LukasLaubert/FerriteMaterialFitter.jl/compare/v0.1.0...HEAD
[0.1.0]: https://github.com/LukasLaubert/FerriteMaterialFitter.jl/releases/tag/v0.1.0
