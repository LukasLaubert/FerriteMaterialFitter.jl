using Test
using FerriteMaterialFitter
using FerriteMaterialFitter: run_simulation, run_qp_simulation, default_build_fe_setup
using FerriteMaterials: Hooke
using DataFrames

# Analytic Hooke oracle (mirrors test_all_load_cases).
const E    = 100.0
const nu   = 0.3
const G    = E / (2 * (1 + nu))
const L    = 1.0
const A_CS = 1.0
const F_TARGET = 1.0

const U_NORMAL    = F_TARGET * L / (E * A_CS)
const STRAIN_NORM = F_TARGET      / (E * A_CS)
const SHEAR_STRAIN = F_TARGET / (G * A_CS)   # engineering shear γ giving τ = F/A

qp_material_builder(p::Dict) = Hooke(p["E"], p["nu"])

ramp_peak(peak, n) = (collect(LinRange(0.0, 1.0, n + 1)), collect(range(0.0, peak; length = n + 1)))

function qp_exp(; load_case, control, peak, input_kind, face_normal_axis, load_component,
                 output_direction, output_kind, output_label, solver="qp",
                 lateral=trues(3))
    ts, vs = ramp_peak(peak, 10)
    rt = Dict{String,Any}(
        "num_simsteps" => 10, "min_timestep" => 1e-8, "max_halvings" => 12,
        "timestep_increase_factor" => 1.1, "newton_max_iters" => 25, "newton_tol" => 1e-10,
        "adaptive_timestep" => true, "solver" => solver,
        "allow_lateral_contraction_x" => lateral[1],
        "allow_lateral_contraction_y" => lateral[2],
        "allow_lateral_contraction_z" => lateral[3],
    )
    geom = Dict{String,Any}("nels" => [2, 2, 2], "dimensions" => [L, 1.0, 1.0],
                            "interpolation_order" => 1, "element_type" => "hypercube", "is_2d" => false)
    Dict{String,Any}(
        "_name" => "$(load_case)_$(control)_$(solver)",
        "Geometry" => geom, "Runtime" => rt,
        "_input_spec" => Dict("name" => "in", "kind" => input_kind,
            "direction" => face_normal_axis * load_component, "unit" => "",
            "values" => Float64.(vs), "header" => "$input_kind $face_normal_axis$load_component"),
        "_target_specs" => [Dict("name" => output_kind * "_" * output_label, "kind" => output_kind,
            "direction" => output_direction, "unit" => "", "values" => zeros(length(ts)),
            "factors" => ones(length(ts)), "slope_factors" => fill(NaN, length(ts)))],
        "_loaded_data" => DataFrame(Time = ts),
        "total_time" => 1.0, "first_time_step" => ts[2], "raw_time_points" => Float64.(ts),
        "load_case" => load_case, "face_normal_axis" => face_normal_axis,
        "load_component" => load_component, "control" => control,
    )
end

params_hooke() = Dict{String,Float64}("E" => E, "nu" => nu)

function run_last(exp)
    model_cfg = Dict("Model" => Dict("Geometry" => exp["Geometry"]))
    times, inputs, out = run_simulation(params_hooke(), exp, model_cfg, qp_material_builder, default_build_fe_setup;
        penalty_mode = true)
    return out[first(keys(out))][end]
end

@testset "QP solver routes and matches analytic Hooke" begin
    # The dispatch must actually pick the QP path for these configs.
    @test FerriteMaterialFitter.use_qp_solver(
        qp_exp(load_case="normal", control="Strain", peak=STRAIN_NORM, input_kind="Strain",
               face_normal_axis="x", load_component="x", output_direction="X",
               output_kind="Stress", output_label="X"), default_build_fe_setup)

    @testset "normal uniaxial force output ($control)" for control in ("Disp", "Strain", "Force", "Stress")
        peak = control == "Disp" ? U_NORMAL : control == "Strain" ? STRAIN_NORM : F_TARGET
        got = run_last(qp_exp(load_case="normal", control=control, peak=peak, input_kind=control,
            face_normal_axis="x", load_component="x", output_direction="X",
            output_kind="Force", output_label="X"))
        @test isfinite(got)
        @test got ≈ F_TARGET atol = 1e-6
    end

    @testset "normal uniaxial stress output = E*strain" begin
        got = run_last(qp_exp(load_case="normal", control="Strain", peak=STRAIN_NORM, input_kind="Strain",
            face_normal_axis="x", load_component="x", output_direction="X",
            output_kind="Stress", output_label="X"))
        @test got ≈ E * STRAIN_NORM atol = 1e-6   # = F_TARGET/A = 1.0
    end

    @testset "free lateral contraction gives zero lateral stress" begin
        got = run_last(qp_exp(load_case="normal", control="Strain", peak=STRAIN_NORM, input_kind="Strain",
            face_normal_axis="x", load_component="x", output_direction="Y",
            output_kind="Stress", output_label="Y"))
        @test abs(got) < 1e-8
    end

    @testset "simple shear routes to FE (not QP)" begin
        # A single material point cannot reproduce the inhomogeneous FE simple-shear
        # field, so QP declines it and the FE path runs instead.
        exp = qp_exp(load_case="simple_shear", control="Strain", peak=SHEAR_STRAIN, input_kind="Strain",
            face_normal_axis="x", load_component="y", output_direction="XY",
            output_kind="Stress", output_label="XY")
        @test !FerriteMaterialFitter.use_qp_solver(exp, default_build_fe_setup)
        got = run_last(exp)                       # runs via FE fallback
        @test isfinite(got) && got > 0.0
    end

    @testset "QP matches FE within discretization" begin
        # Same config, QP vs FE, should agree closely for this homogeneous case.
        base = (load_case="normal", control="Strain", peak=STRAIN_NORM, input_kind="Strain",
                face_normal_axis="x", load_component="x", output_direction="X",
                output_kind="Stress", output_label="X")
        qp = run_last(qp_exp(; base..., solver="qp"))
        fe = run_last(qp_exp(; base..., solver="fe"))
        @test qp ≈ fe rtol = 1e-6
    end
end

@testset "solver modes: fe / qp / qp_checked" begin
    FMF = FerriteMaterialFitter
    rt(s) = Dict{String,Any}("solver" => s)
    @test !FMF._solver_is_qp(rt("fe"))
    @test FMF._solver_is_qp(rt("qp")) && !FMF._solver_is_qp_checked(rt("qp"))
    @test FMF._solver_is_qp(rt("qp_checked")) && FMF._solver_is_qp_checked(rt("qp_checked"))
    @test FMF._solver_is_qp_checked(rt("QP Checked"))   # fuzzy: case/whitespace

    base = (load_case="normal", control="Strain", peak=STRAIN_NORM, input_kind="Strain",
            face_normal_axis="x", load_component="x", output_direction="X",
            output_kind="Stress", output_label="X")
    config = Dict{String,Any}(
        "Parameters" => Dict{String,Any}("E" => Dict("start" => E), "nu" => Dict("start" => nu)),
        "Model" => Dict{String,Any}("Geometry" => Dict{String,Any}()),
    )
    state = FMF.OptimizationState()

    # Plain `qp` is trusted: the startup calibration must not touch it.
    exps = Dict[qp_exp(; base..., solver="qp")]
    FMF.calibrate_qp_solver!(exps, config, qp_material_builder, default_build_fe_setup, state)
    @test exps[1]["Runtime"]["solver"] == "qp"

    # `qp_checked` is validated and (matching for Hooke) kept on the QP path.
    exps = Dict[qp_exp(; base..., solver="qp_checked")]
    FMF.calibrate_qp_solver!(exps, config, qp_material_builder, default_build_fe_setup, state)
    @test exps[1]["Runtime"]["solver"] == "qp_checked"

    # The final check runs cleanly at given best-fit parameters for a matching case.
    FMF.final_check_qp_solver(exps, config, qp_material_builder, default_build_fe_setup, state, params_hooke())
    @test exps[1]["Runtime"]["solver"] == "qp_checked"   # reporting only, never rewrites
end
