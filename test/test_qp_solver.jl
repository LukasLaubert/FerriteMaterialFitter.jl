using Test
using FerriteMaterialFitter
using FerriteMaterialFitter: run_simulation, run_qp_simulation, default_build_fe_setup
using FerriteSolidMechanics: Hooke, NeoHooke
using DataFrames

# Analytic Hooke oracle (mirrors test_all_load_cases)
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
qp_neohooke_builder(p::Dict) = NeoHooke(p["E"], p["nu"])

ramp_peak(peak, n) = (collect(LinRange(0.0, 1.0, n + 1)), collect(range(0.0, peak; length = n + 1)))

function qp_exp(; load_case, control, peak, input_kind, face_normal_axis, load_component,
                 output_direction, output_kind, output_label, solver="qp",
                 lateral=trues(3), nels=[2, 2, 2], dims=[L, 1.0, 1.0])
    ts, vs = ramp_peak(peak, 10)
    rt = Dict{String,Any}(
        "num_simsteps" => 10, "min_timestep" => 1e-8, "max_halvings" => 12,
        "timestep_increase_factor" => 1.1, "newton_max_iters" => 25, "newton_tol" => 1e-10,
        "adaptive_timestep" => true, "solver" => solver,
        "allow_lateral_contraction_x" => lateral[1],
        "allow_lateral_contraction_y" => lateral[2],
        "allow_lateral_contraction_z" => lateral[3],
    )
    geom = Dict{String,Any}("nels" => nels, "dimensions" => dims,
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
    # The dispatch must actually pick the QP path for these configs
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

    @testset "end shear (load_case=shear) routes to FE (not QP)" begin
        # Non-homogeneous end shear (`shear`, clamped base) falls back to FE
        exp = qp_exp(load_case="shear", control="Disp", peak=SHEAR_STRAIN, input_kind="Disp",
            face_normal_axis="x", load_component="y", output_direction="XY",
            output_kind="Stress", output_label="XY")
        @test !FerriteMaterialFitter.use_qp_solver(exp, default_build_fe_setup)
        got = run_last(exp)
        @test isfinite(got) && got > 0.0
    end

    @testset "QP matches FE within discretization" begin
        # Same config, QP vs FE, should agree closely for this homogeneous case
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

    # Plain `qp` is trusted: the startup calibration must not touch it
    exps = Dict[qp_exp(; base..., solver="qp")]
    FMF.calibrate_qp_solver!(exps, config, qp_material_builder, default_build_fe_setup, state)
    @test exps[1]["Runtime"]["solver"] == "qp"

    # `qp_checked` is validated and (matching for Hooke) kept on the QP path
    exps = Dict[qp_exp(; base..., solver="qp_checked")]
    FMF.calibrate_qp_solver!(exps, config, qp_material_builder, default_build_fe_setup, state)
    @test exps[1]["Runtime"]["solver"] == "qp_checked"

    # The final check runs cleanly at given best-fit parameters for a matching case
    FMF.final_check_qp_solver(exps, config, qp_material_builder, default_build_fe_setup, state, params_hooke())
    @test exps[1]["Runtime"]["solver"] == "qp_checked"   # reporting only, never rewrites
end

@testset "QP simple_shear (all directions, controls, nonlinear, multi-element hint)" begin
    FMF = FerriteMaterialFitter

    @testset "direction $fn -> $lc ($control)" for (fn, lc) in (
        ("x", "y"), ("x", "z"), ("y", "z"), ("y", "x"), ("z", "x"), ("z", "y")
    ), control in ("Disp", "Strain", "Force", "Stress", "NominalStress")
        dir = uppercase(fn * lc)
        peak = control in ("Disp", "Strain") ? SHEAR_STRAIN : F_TARGET
        exp_qp = qp_exp(load_case="simple_shear", control=control, peak=peak, input_kind=control,
            face_normal_axis=fn, load_component=lc, output_direction=dir,
            output_kind=(control in ("Force", "Stress", "NominalStress") ? "Strain" : "Stress"),
            output_label=dir, solver="qp", nels=[1, 1, 1])
        exp_fe = deepcopy(exp_qp); exp_fe["Runtime"]["solver"] = "fe"

        @test FMF.use_qp_solver(exp_qp, default_build_fe_setup)
        @test run_last(exp_qp) ≈ run_last(exp_fe) rtol = 1e-6
    end

    @testset "finite-strain NeoHooke simple_shear vs 1x1x1 FE" for control in ("Strain", "Stress", "NominalStress"), free_t in (true, false)
        peak = control == "Strain" ? 0.4 : 12.0
        out_kind = control == "Strain" ? "Stress" : "Strain"
        exp_qp = qp_exp(load_case="simple_shear", control=control, peak=peak, input_kind=control,
            face_normal_axis="x", load_component="z", output_direction="XZ",
            output_kind=out_kind, output_label="XZ", solver="qp",
            lateral=(true, free_t, true), nels=[1, 1, 1])
        exp_fe = deepcopy(exp_qp); exp_fe["Runtime"]["solver"] = "fe"

        model_cfg = Dict("Model" => Dict("Geometry" => exp_qp["Geometry"]))
        tq, _, oq = run_simulation(params_hooke(), exp_qp, model_cfg, qp_neohooke_builder, default_build_fe_setup; penalty_mode=true)
        tf, _, of = run_simulation(params_hooke(), exp_fe, model_cfg, qp_neohooke_builder, default_build_fe_setup; penalty_mode=true)
        @test oq[first(keys(oq))][end] ≈ of[first(keys(of))][end] rtol = 1e-5
    end

    @testset "multi-element simple_shear warns and qp_checked falls back to FE" begin
        exp_m = qp_exp(load_case="simple_shear", control="Strain", peak=SHEAR_STRAIN, input_kind="Strain",
            face_normal_axis="x", load_component="y", output_direction="XY",
            output_kind="Stress", output_label="XY", solver="qp_checked", nels=[2, 2, 2])
        @test_logs (:warn, r"multi-element mesh.*traction-free side faces") match_mode=:any FMF.use_qp_solver(exp_m, default_build_fe_setup)

        cfg = Dict{String,Any}(
            "Parameters" => Dict{String,Any}("E" => Dict("start" => E), "nu" => Dict("start" => nu)),
            "Model" => Dict{String,Any}("Geometry" => exp_m["Geometry"]),
        )
        FMF.calibrate_qp_solver!(Dict[exp_m], cfg, qp_material_builder, default_build_fe_setup, FMF.OptimizationState())
        @test exp_m["Runtime"]["solver"] == "fe"
    end

    @testset "QP export_and_plot_results with save_vtk=true runs FE pass for VTK" begin
        exp_vtk = qp_exp(load_case="normal", control="Strain", peak=STRAIN_NORM, input_kind="Strain",
            face_normal_axis="x", load_component="x", output_direction="X",
            output_kind="Stress", output_label="X", solver="qp", nels=[1, 1, 1])
        cfg_vtk = Dict{String,Any}(
            "Model" => Dict{String,Any}("Geometry" => exp_vtk["Geometry"]),
            "Output" => Dict{String,Any}("save_plots" => false, "save_input_plots" => false, "save_csv" => false, "save_vtk" => true, "vtk_mode" => "final"),
        )
        mktempdir() do out_dir
            FMF.export_and_plot_results(cfg_vtk, Dict[exp_vtk], params_hooke(), qp_material_builder, default_build_fe_setup, out_dir)
            vtu_files = filter(f -> endswith(f, ".vtu"), readdir(out_dir))
            @test !isempty(vtu_files)
            @test exp_vtk["Runtime"]["solver"] == "qp"   # caller's solver setting preserved
        end
    end
end

@testset "QP non-cubic dims and simple_shear qp_checked" begin
    FMF = FerriteMaterialFitter
    noncubic_dims = [2.0, 3.0, 4.0]
    ts = collect(LinRange(0.0, 1.0, 11))

    @testset "non-cubic normal ($control) matches 1x1x1 FE" for control in ("Strain", "Stress")
        peak = control == "Strain" ? 0.05 : 4.0
        exp_qp = qp_exp(load_case="normal", control=control, peak=peak, input_kind=control,
            face_normal_axis="x", load_component="x", output_direction="XX",
            output_kind="Stress", output_label="XX", solver="qp", nels=[1, 1, 1], dims=noncubic_dims)
        exp_qp["_target_specs"] = [
            Dict("name" => k * "_XX", "kind" => k, "direction" => "XX", "unit" => "",
                 "values" => zeros(length(ts)), "factors" => ones(length(ts)), "slope_factors" => fill(NaN, length(ts)))
            for k in ("Stress", "NominalStress", "Force", "Disp")
        ]
        push!(exp_qp["_target_specs"], Dict("name" => "Poisson_X", "kind" => "Poisson", "direction" => "X",
            "unit" => "", "values" => zeros(length(ts)), "factors" => ones(length(ts)), "slope_factors" => fill(NaN, length(ts))))
        exp_fe = deepcopy(exp_qp); exp_fe["Runtime"]["solver"] = "fe"

        model_cfg = Dict("Model" => Dict("Geometry" => exp_qp["Geometry"]))
        _, _, oq = run_simulation(params_hooke(), exp_qp, model_cfg, qp_material_builder, default_build_fe_setup; penalty_mode=true)
        _, _, of = run_simulation(params_hooke(), exp_fe, model_cfg, qp_material_builder, default_build_fe_setup; penalty_mode=true)
        for k in keys(oq)
            @test oq[k][2:end] ≈ of[k][2:end] rtol = 1e-6
        end
    end

    @testset "non-cubic simple_shear ($control) matches 1x1x1 FE" for control in ("Strain", "Force")
        peak = control == "Strain" ? 0.05 : 24.0   # A0_x = 3*4 = 12
        exp_qp = qp_exp(load_case="simple_shear", control=control, peak=peak, input_kind=control,
            face_normal_axis="x", load_component="z", output_direction="XZ",
            output_kind="Stress", output_label="XZ", solver="qp", nels=[1, 1, 1], dims=noncubic_dims)
        exp_qp["_target_specs"] = [
            Dict("name" => k * "_XZ", "kind" => k, "direction" => "XZ", "unit" => "",
                 "values" => zeros(length(ts)), "factors" => ones(length(ts)), "slope_factors" => fill(NaN, length(ts)))
            for k in ("Stress", "NominalStress", "Strain", "Force", "Disp")
        ]
        exp_fe = deepcopy(exp_qp); exp_fe["Runtime"]["solver"] = "fe"

        model_cfg = Dict("Model" => Dict("Geometry" => exp_qp["Geometry"]))
        _, _, oq = run_simulation(params_hooke(), exp_qp, model_cfg, qp_material_builder, default_build_fe_setup; penalty_mode=true)
        _, _, of = run_simulation(params_hooke(), exp_fe, model_cfg, qp_material_builder, default_build_fe_setup; penalty_mode=true)
        for k in keys(oq)
            @test oq[k] ≈ of[k] rtol = 1e-6
        end
    end

    @testset "1x1x1 simple_shear qp_checked startup and final check" begin
        exp_chk = qp_exp(load_case="simple_shear", control="Strain", peak=SHEAR_STRAIN, input_kind="Strain",
            face_normal_axis="x", load_component="z", output_direction="XZ",
            output_kind="Stress", output_label="XZ", solver="qp_checked", nels=[1, 1, 1])
        cfg = Dict{String,Any}(
            "Parameters" => Dict{String,Any}("E" => Dict("start" => E), "nu" => Dict("start" => nu)),
            "Model" => Dict{String,Any}("Geometry" => exp_chk["Geometry"]),
        )
        state = FMF.OptimizationState()
        FMF.calibrate_qp_solver!(Dict[exp_chk], cfg, qp_material_builder, default_build_fe_setup, state)
        @test exp_chk["Runtime"]["solver"] == "qp_checked"
        FMF.final_check_qp_solver(Dict[exp_chk], cfg, qp_material_builder, default_build_fe_setup, state, params_hooke())
        @test exp_chk["Runtime"]["solver"] == "qp_checked"
    end

    @testset "normal with Poisson_X passes qp_checked and interior NaN still fails" begin
        exp_pois = qp_exp(load_case="normal", control="Strain", peak=STRAIN_NORM, input_kind="Strain",
            face_normal_axis="x", load_component="x", output_direction="XX",
            output_kind="Stress", output_label="XX", solver="qp_checked", nels=[1, 1, 1])
        push!(exp_pois["_target_specs"], Dict("name" => "Poisson_X", "kind" => "Poisson", "direction" => "X",
            "unit" => "", "values" => zeros(length(ts)), "factors" => ones(length(ts)), "slope_factors" => fill(NaN, length(ts))))
        cfg = Dict{String,Any}(
            "Parameters" => Dict{String,Any}("E" => Dict("start" => E), "nu" => Dict("start" => nu)),
            "Model" => Dict{String,Any}("Geometry" => exp_pois["Geometry"]),
        )
        state = FMF.OptimizationState()
        FMF.calibrate_qp_solver!(Dict[exp_pois], cfg, qp_material_builder, default_build_fe_setup, state)
        @test exp_pois["Runtime"]["solver"] == "qp_checked"
        FMF.final_check_qp_solver(Dict[exp_pois], cfg, qp_material_builder, default_build_fe_setup, state, params_hooke())
        @test exp_pois["Runtime"]["solver"] == "qp_checked"

        t_arr = [0.0, 0.25, 0.5, 0.75, 1.0]
        @test FMF._qp_series_match(t_arr, Dict("Poisson_X" => [NaN, 0.3, 0.3, 0.3, 0.3]),
                                   t_arr, Dict("Poisson_X" => [NaN, 0.3, 0.3, 0.3, 0.3]))
        @test !FMF._qp_series_match(t_arr, Dict("Poisson_X" => [NaN, 0.3, NaN, 0.3, 0.3]),
                                    t_arr, Dict("Poisson_X" => [NaN, 0.3, 0.3, 0.3, 0.3]))
    end
end
