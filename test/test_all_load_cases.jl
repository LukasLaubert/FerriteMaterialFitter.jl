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

const U_NORMAL    = F_TARGET * L / (E * A_CS)
const STRAIN_NORM = F_TARGET      / (E * A_CS)
const SHEAR_U     = F_TARGET * L / (G * A_CS)
const F_APPLIED   = F_TARGET
const SIGMA       = F_TARGET      / A_CS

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

ramp_peak(peak::Float64, n_steps::Int = 10, t_end::Float64 = 1.0) =
    (collect(LinRange(0.0, t_end, n_steps + 1)), collect(range(0.0, peak; length = n_steps + 1)))

function make_exp_config(; load_case::String, control::String, peak_value::Float64,
                          input_kind::String,
                          face_normal_axis::String, load_component::String,
                          output_direction::String, output_kind::String,
                          output_axis_label::String,
                          boundary_handling::String = "minimal_anchor",
                          n_steps::Int = 10, t_end::Float64 = 1.0)
    ts, vs = ramp_peak(peak_value, n_steps, t_end)
    exp = Dict{String,Any}(
        "_name"           => "$(load_case)_$(control)",
        "_sheetname"      => "$(load_case)_$(control)",
        "Geometry"        => base_geom(),
        "Runtime"         => base_runtime(),
        "inputs"          => ["Input_$(load_case)"],
        "outputs"         => [output_kind * "_" * output_axis_label],
        "_input_spec"     => Dict(
            "name"      => "Input_$(load_case)",
            "kind"      => input_kind,
            "direction" => face_normal_axis * load_component,
            "unit"      => "",
            "values"    => Float64.(vs),
            "header"    => "$input_kind $face_normal_axis$load_component",
        ),
        "_target_specs"   => [
            Dict(
                "name"          => output_kind * "_" * output_axis_label,
                "kind"          => output_kind,
                "direction"     => output_direction,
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
        "load_case"      => load_case,
        "face_normal_axis" => face_normal_axis,
        "load_component"   => load_component,
        "control"        => control,
    )
    exp["Runtime"]["boundary_handling"] = boundary_handling
    return exp
end

function run_case(; kwargs...)
    exp = make_exp_config(; kwargs...)
    params = Dict{String,Float64}("E" => E, "nu" => nu)
    model_cfg = Dict("Model" => Dict("Geometry" => base_geom()))
    times, inputs, outputs = run_simulation(
        params, exp, model_cfg, material_builder, default_build_fe_setup;
        return_diagnostics = false, penalty_mode = true,
    )
    return outputs[first(keys(outputs))][end]
end

function peak_for(load_case::String, control::String)
    if load_case == "normal"
        control == "Disp"   && return U_NORMAL
        control == "Strain" && return STRAIN_NORM
        control == "Force"  && return F_APPLIED
        control == "Stress" && return SIGMA
    elseif load_case in ("simple_shear", "shear")
        control == "Disp"   && return SHEAR_U
        control == "Strain" && return SHEAR_U / L
        control == "Force"  && return F_APPLIED
        control == "Stress" && return SIGMA
    end
    error("Unknown combo: $load_case / $control")
end

# Tolerances:
# - TOL_TIGHT for analytical cases (Force/Stress, normal/Disp/Strain): exact 1.0.
# - For shear Disp/Strain, the Fitter's reaction depends on the BCs and mesh,
#   not on a clean analytical value. We accept any positive, finite value
#   bounded by SHEAR_UPPER_BOUND * F_TARGET.
const TOL_TIGHT         = 1e-6
const SHEAR_UPPER_BOUND = 2.0

@testset "Comprehensive force extraction" begin

    @testset "$load_case / $control / $boundary" for boundary in ("minimal_anchor", "full_clamp"),
                                                 load_case in ("normal", "simple_shear", "shear"),
                                                 control in ("Disp", "Strain", "Force", "Stress")

        peak = peak_for(load_case, control)
        load_comp = load_case == "normal" ? "x" : "y"
        got = run_case(;
            load_case         = load_case,
            control           = control,
            peak_value        = peak,
            input_kind        = control,
            face_normal_axis  = "x",
            load_component    = load_comp,
            output_direction  = load_comp == "x" ? "X" : "Y",
            output_kind       = "Force",
            output_axis_label = load_comp == "x" ? "X" : "Y",
            boundary_handling = boundary,
        )

        if control in ("Force", "Stress") || load_case == "normal"
            @test isfinite(got)
            @test got ≈ F_TARGET atol = TOL_TIGHT
        else
            # simple_shear / shear Disp or Strain: FEM-ground-truth value,
            # not analytical. Just check finite, positive, bounded.
            @test isfinite(got)
            @test got > 0.0
            @test got < SHEAR_UPPER_BOUND * F_TARGET
        end
    end

    @testset "lateral force output under Force/Stress (expect 0)" for load_case in ("normal", "simple_shear", "shear"),
                                                                 control in ("Force", "Stress")

        peak = peak_for(load_case, control)
        got = run_case(;
            load_case         = load_case,
            control           = control,
            peak_value        = peak,
            input_kind        = control,
            face_normal_axis  = "x",
            load_component    = "y",
            output_direction  = "Z",
            output_kind       = "Force",
            output_axis_label = "Z",
            boundary_handling = "minimal_anchor",
        )
        @test isfinite(got)
        @test abs(got) < 1e-8
    end
end
