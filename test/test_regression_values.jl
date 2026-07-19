using Test
using FerriteMaterialFitter
using FerriteMaterialFitter: run_simulation
using FerriteMaterials: Hooke, Hooke2D
using DataFrames

const E    = 100.0
const nu   = 0.3
const G    = E / (2 * (1 + nu))
const L    = 1.0
const A_CS = 1.0
const F_TARGET = 1.0
const SHEAR_U  = F_TARGET * L / (G * A_CS)   # ~0.026

const NX, NY, NZ = 4, 2, 2

material_builder(p::Dict) = Hooke(p["E"], p["nu"])

function base_runtime()
    return Dict{String,Any}(
        "num_simsteps"               => 10,
        "start_timestep"             => nothing,
        "max_timestep"               => nothing,
        "min_timestep"               => 1e-8,
        "max_halvings"               => 12,
        "timestep_increase_factor"   => 1.1,
        "newton_max_iters"           => 25,
        "newton_tol"                 => 1e-10,
        "error_factor"               => 1.0,
        "slope_error_factor"         => 0.0,
        "penalty_value"              => 1e9,
        "adaptive_timestep"          => true,
        "allow_lateral_contraction"  => true,
    )
end

function base_geom()
    return Dict{String,Any}(
        "type"                => "Hexahedron",
        "nels"                => [NX, NY, NZ],
        "dimensions"          => [L, 1.0, 1.0],
        "interpolation_order" => 1,
        "element_type"        => "hypercube",
        "is_2d"               => false,
    )
end

ramp_peak(peak::Float64, n_steps::Int = 10, t_end::Float64 = 1.0) =
    (collect(LinRange(0.0, t_end, n_steps + 1)), collect(range(0.0, peak; length = n_steps + 1)))

function make_exp_config(; boundary_handling::String)
    ts, vs = ramp_peak(SHEAR_U)
    runtime = base_runtime()
    runtime["boundary_handling"] = boundary_handling
    return Dict{String,Any}(
        "_name"           => "simple_shear_disp",
        "_sheetname"      => "simple_shear_disp",
        "Geometry"        => base_geom(),
        "Runtime"         => runtime,
        "inputs"          => ["Input_simple_shear"],
        "outputs"         => ["Force_Y"],
        "_input_spec"     => Dict(
            "name"      => "Input_simple_shear",
            "kind"      => "Disp",
            "direction" => "xy",
            "unit"      => "",
            "values"    => Float64.(vs),
            "header"    => "Disp xy",
        ),
        "_target_specs"   => [
            Dict(
                "name"          => "Force_Y",
                "kind"          => "Force",
                "direction"     => "Y",
                "unit"          => "",
                "values"        => zeros(length(ts)),
                "factors"       => ones(length(ts)),
                "slope_factors" => fill(NaN, length(ts)),
            ),
        ],
        "_loaded_data"   => DataFrame(Time = ts),
        "total_time"     => 1.0,
        "first_time_step"=> ts[2],
        "raw_time_points"=> Float64.(ts),
        "load_case"      => "simple_shear",
        "face_normal_axis" => "x",
        "load_component"   => "y",
        "control"        => "Disp",
    )
end

function run_simple_shear(boundary_handling::String)
    exp = make_exp_config(; boundary_handling = boundary_handling)
    params = Dict{String,Float64}("E" => E, "nu" => nu)
    model_cfg = Dict("Model" => Dict("Geometry" => base_geom()))
    times, inputs, outputs = run_simulation(
        params, exp, model_cfg, material_builder, default_build_fe_setup;
        return_diagnostics = false, penalty_mode = true,
    )
    return outputs["Force_Y"][end]
end

# FEM-ground-truth values for the 4x2x2 mesh with Hooke (E=100, nu=0.3):
# - simple_shear + minimal_anchor = 0.762579  (bottom-plate grip, lateral faces free)
# - simple_shear + full_clamp     = 0.771051  (legacy clamp with lateral face constraints)
# These are deterministic for this mesh/material/BC combination. The test
# pins them with a tight tolerance so future Fitter changes don't silently
# shift the reaction.
const TOL = 1e-4

@testset "Regression values for simple_shear/Disp reactions" begin
    got_min = run_simple_shear("minimal_anchor")
    @printf("    simple_shear/Disp + minimal_anchor = %.6f  (expected ~0.762579)\n", got_min)
    @test isfinite(got_min)
    @test got_min ≈ 0.762579 atol = TOL

    got_full = run_simple_shear("full_clamp")
    @printf("    simple_shear/Disp + full_clamp     = %.6f  (expected ~0.771051)\n", got_full)
    @test isfinite(got_full)
    @test got_full ≈ 0.771051 atol = TOL
end
