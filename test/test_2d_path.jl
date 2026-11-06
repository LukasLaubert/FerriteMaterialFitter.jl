using Test
using FerriteMaterialFitter
using FerriteMaterialFitter: run_simulation
using FerriteSolidMechanics: Hooke2D
using DataFrames

const E    = 100.0
const nu   = 0.3
const L    = 1.0
const A_CS = 1.0
const F_TARGET = 1.0
const EPS  = 0.01

const NX, NY = 4, 2
const THICKNESS = 1.0

function material_builder(p::Dict)
    is_2d = get(p, "is_2d", 0.0) > 0.5
    plane_stress = get(p, "is_plane_stress", 0.0) > 0.5
    if is_2d
        return Hooke2D(p["E"], p["nu"]; plane_stress = plane_stress)
    else
        return Hooke(p["E"], p["nu"])
    end
end

function base_runtime(; plane_stress::Bool = true)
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
        "allow_lateral_contraction_x" => true,
        "allow_lateral_contraction_y" => true,
        # z is the dropped axis in 2D; if true, plane stress; if false, plane strain
        "allow_lateral_contraction_z" => plane_stress,
        "is_plane_stress"             => plane_stress,
    )
end

function base_geom_2d(; thickness::Float64 = THICKNESS)
    return Dict{String,Any}(
        "type"                => "Hexahedron",
        "nels"                => [NX, NY, 1],
        "dimensions"          => [L, 1.0, thickness],
        "interpolation_order" => 1,
        "element_type"        => "hypercube",
        "is_2d"               => true,
        "dropped_axis"        => 3,
        "kept_axes"           => [1, 2],
    )
end

ramp_peak(peak::Float64, n_steps::Int = 10, t_end::Float64 = 1.0) =
    (collect(LinRange(0.0, t_end, n_steps + 1)), collect(range(0.0, peak; length = n_steps + 1)))

function make_exp_config_2d(; thickness::Float64 = THICKNESS,
                              plane_stress::Bool = true)
    ts, vs = ramp_peak(EPS * L)
    return Dict{String,Any}(
        "_name"           => "tension_2d",
        "_sheetname"      => "tension_2d",
        "Geometry"        => base_geom_2d(; thickness = thickness),
        "Runtime"         => base_runtime(; plane_stress = plane_stress),
        "inputs"          => ["InputX"],
        "outputs"         => ["ForceX"],
        "_input_spec"     => Dict(
            "name"      => "InputX",
            "kind"      => "Disp",
            "direction" => "X",
            "unit"      => "",
            "values"    => Float64.(vs),
            "header"    => "Disp X",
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
        "total_time"     => 1.0,
        "first_time_step"=> ts[2],
        "raw_time_points"=> Float64.(ts),
        "load_case"      => "normal",
        "face_normal_axis" => "x",
        "load_component"   => "x",
        "control"        => "Disp",
    )
end

function run_2d_tension(; thickness::Float64 = THICKNESS, plane_stress::Bool = true)
    exp = make_exp_config_2d(; thickness = thickness, plane_stress = plane_stress)
    params = Dict{String,Float64}("E" => E, "nu" => nu)
    model_cfg = Dict("Model" => Dict("Geometry" => base_geom_2d(; thickness = thickness)))
    times, inputs, outputs = run_simulation(
        params, exp, model_cfg, material_builder, default_build_fe_setup;
        return_diagnostics = false, penalty_mode = true,
    )
    return outputs["ForceX"][end]
end

@testset "2D code path" begin
    @testset "plane stress (z free) thickness=1.0" begin
        f = run_2d_tension(; thickness = 1.0, plane_stress = true)
        @printf("    2D plane-stress tension, t=1.0  ->  F = %.6f  (expected ~1.0)\n", f)
        @test isfinite(f)
        @test f > 0.0
        # Plane stress with eps_yy free, eps_zz free, applied eps_xx = 0.01, E = 100:
        # sigma_xx = E * eps_xx = 1.0; F = sigma_xx * A_yz = 1.0 * 1.0 = 1.0
        @test f ≈ F_TARGET rtol = 1e-2
    end

    @testset "thickness scales the total force" begin
        f1 = run_2d_tension(; thickness = 1.0, plane_stress = true)
        f2 = run_2d_tension(; thickness = 2.0, plane_stress = true)
        @printf("    2D plane-stress t=1.0 F=%.6f  vs  t=2.0 F=%.6f  (ratio %.4f)\n",
                f1, f2, f2 / f1)
        @test isfinite(f1)
        @test isfinite(f2)
        @test f2 ≈ 2 * f1 rtol = 1e-3
    end

    @testset "plane strain (z constrained) is stiffer than plane stress" begin
        f_stress = run_2d_tension(; thickness = 1.0, plane_stress = true)
        f_strain = run_2d_tension(; thickness = 1.0, plane_stress = false)
        @printf("    2D plane-stress F=%.6f  vs  plane-strain F=%.6f\n", f_stress, f_strain)
        @test isfinite(f_stress)
        @test isfinite(f_strain)
        # Plane strain effective Young's modulus = E / (1 - nu^2) ≈ 1.099 * E
        @test f_strain > f_stress
        @test f_strain ≈ f_stress / (1 - nu^2) rtol = 1e-2
    end
end
