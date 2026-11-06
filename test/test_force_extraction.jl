using Test
using FerriteMaterialFitter
using FerriteMaterialFitter: run_simulation
using FerriteSolidMechanics: Hooke, Hooke2D
using DataFrames
using Printf

const E    = 100.0
const nu   = 0.3
const L    = 1.0
const A_CS = 1.0
const EPS  = 0.01
const EXPECTED_FORCE = E * A_CS * EPS   # 1.0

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
        "boundary_handling"          => "minimal_anchor",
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

function ramp_values(peak::Float64, n_steps::Int = 10, t_end::Float64 = 1.0)
    ts = collect(LinRange(0.0, t_end, n_steps + 1))
    vs = collect(range(0.0, peak; length = n_steps + 1))
    return ts, vs
end

function make_exp_config(; control::String, peak_value::Float64,
                          n_steps::Int = 10, t_end::Float64 = 1.0)
    ts, vs = ramp_values(peak_value, n_steps, t_end)
    input_kind = lowercase(control)
    exp_conf = Dict{String,Any}(
        "_name"           => "tension_$control",
        "_sheetname"      => "tension_$control",
        "Geometry"        => base_geom(),
        "Runtime"         => base_runtime(),
        "inputs"          => ["InputX"],
        "outputs"         => ["ForceX"],
        "_input_spec"     => Dict(
            "name"      => "InputX",
            "kind"      => input_kind,
            "direction" => "X",
            "unit"      => "",
            "values"    => Float64.(vs),
            "header"    => "$input_kind X",
        ),
        "_target_specs"   => [
            Dict(
                "name"          => "ForceX",
                "kind"          => "Force",
                "direction"     => "X",
                "unit"          => "",
                "values"        => zeros(length(ts)),
                "factors"       => ones(length(ts)),
                "slope_factors" => fill(NaN, length(ts)),
            ),
        ],
        "_loaded_data"   => DataFrame(Time = ts),
        "total_time"     => t_end,
        "first_time_step"=> ts[2],
        "raw_time_points"=> Float64.(ts),
        "load_case"      => "normal",
        "face_normal_axis" => "x",
        "load_component"   => "x",
        "control"        => control,
    )
    return exp_conf
end

function run_one(control::String, peak_value::Float64)
    exp_conf   = make_exp_config(; control = control, peak_value = peak_value)
    params     = Dict{String,Float64}("E" => E, "nu" => nu)
    model_cfg  = Dict("Model" => Dict("Geometry" => base_geom()))
    times, inputs, outputs = run_simulation(
        params, exp_conf, model_cfg, material_builder, default_build_fe_setup;
        return_diagnostics = false, penalty_mode = true,
    )
    return times, inputs, outputs
end

@testset "Force extraction (Disp vs Force control)" begin
    times_A, inputs_A, outputs_A = run_one("Disp",  EPS * L)         # u = 0.01
    times_B, inputs_B, outputs_B = run_one("Force", EXPECTED_FORCE)  # F = 1.0

    force_A = outputs_A["ForceX"][end]
    force_B = outputs_B["ForceX"][end]

    @printf("    Disp control  -  Fitter output  = %.6f  (expected %.4f)\n", force_A, EXPECTED_FORCE)
    @printf("    Force control -  Fitter output  = %.6f  (expected %.4f)\n", force_B, EXPECTED_FORCE)

    @test isfinite(force_A)
    @test force_A ≈ EXPECTED_FORCE atol = 1e-6
    @test isfinite(force_B)
    @test force_B ≈ EXPECTED_FORCE atol = 1e-6
end
