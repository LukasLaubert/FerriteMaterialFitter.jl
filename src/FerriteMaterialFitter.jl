module FerriteMaterialFitter

using Ferrite
using Optim
using BlackBoxOptim
using CSV
using DataFrames
using TOML
using Tensors
using LinearAlgebra
using JLD2
using Printf
using XLSX
using Dates
using Interpolations
using Random
using SparseArrays

using FerriteMaterials
# Re-exporting materials and states for projects
export AbstractMaterial, AbstractMaterialState, NoState,
    is_linear, create_state, update_state!,
    deformation_gradient,
    Linearelasticity, Hooke, Hooke2D, Hyperelasticity, NeoHooke,
    VEVPZhaoAT, VEVPZhaoAD,
    VEPDDetrez,
    VEVPMustafaAD

# Include core components
include("ConfigParser.jl")
include("DataProcessor.jl")
include("DefaultFESetup.jl")
include("SimulationRunner.jl")
include("OutputManager.jl")
include("Optimizer.jl")
include("Visualization.jl")

export run_optimization, load_config, default_build_fe_setup,
    load_experiments_for_config, interpolate_series, compute_experiment_error

end