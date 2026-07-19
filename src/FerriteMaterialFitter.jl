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
    LocalAssemblyFailure, RemoteAssemblyFailure,
    is_linear, create_state, update_state!, revert_state!, copy_state!,
    deformation_gradient, compute_PK1_3D, update_state_from_3D!,
    TimeStepController, TimeStepControllerExhausted, accept_step!, reject_step!, reset!,
    GenericMaterialAssembler, create_assembler, stiffness_matrix, try_stiffness_matrix,
    compute_forces, compute_stresses, update_states!, revert_states!,
    Hooke, Hooke2D, NeoHooke, ArrudaBoyce, MooneyRivlin, Ogden, J2Plasticity,
    VEPD_Detrez2010, VEPD_Detrez2010ConvergenceError,
    VEVP_Zhao2021_AD, VEVP_Zhao2021_AT,
    VEVP_MOAMMM, VEVP_MOAMMMConvergenceError,
    PlaneStrain, PlaneStress, PlaneStressConvergenceError

# Include core components
include("ConfigParser.jl")
include("DataProcessor.jl")
include("DefaultFESetup.jl")
include("SimulationRunner.jl")
include("QPSolver.jl")
include("OutputManager.jl")
include("Optimizer.jl")
include("Visualization.jl")

export run_optimization, load_config, default_build_fe_setup,
    load_experiments_for_config, interpolate_series, compute_experiment_error

function __init__()
    # Headless sessions (CI, background jobs, redirected stdout): GR's default
    # interactive Qt workstation can hang indefinitely without a window station.
    # Force the offscreen PNG workstation unless the user chose one or runs
    # interactively (a REPL or a terminal-attached script keeps its preview).
    if !haskey(ENV, "GKSwstype") && !isinteractive() && !(stdout isa Base.TTY)
        ENV["GKSwstype"] = "100"
    end
end

end