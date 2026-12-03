using Test
using FerriteMaterialFitter
using FerriteMaterialFitter: run_simulation, run_qp_simulation, default_build_fe_setup,
    canonical_quantity_name, compute_target_error, compute_experiment_error,
    save_best_params, load_config, parse_experiment_sheet, OptimizationState,
    export_and_plot_results, export_simulation_vtk, objective_function,
    calibrate_qp_solver!, analyze_2d_geometry!, _compile_formulas!, apply_formulas!
using FerriteSolidMechanics: Hooke, Hooke2D, NeoHooke, J2Plasticity, VEPD_Detrez2010,
    VEVP_Zhao2021_AD, VEVP_Zhao2021_AT, PlaneStrain, PlaneStress
using DataFrames
using TOML
using XLSX

function _make_synthetic_exp(;
    name::String="exp",
    load_case::String="normal",
    control::String="Disp",
    face_normal_axis::String="x",
    load_component::String="x",
    peak::Float64=0.01,
    n_steps::Int=10,
    t_end::Float64=1.0,
    dims::Vector{Float64}=[1.0, 1.0, 1.0],
    nels::Vector{Int}=[2, 2, 2],
    is_2d::Bool=false,
    dropped_axis::Int=-1,
    kept_axes::Vector{Int}=[1, 2, 3],
    boundary_handling::String="minimal_anchor",
    allow_lateral::NTuple{3,Bool}=(true, true, true),
    is_plane_stress::Bool=true,
    solver::String="fe",
    targets::Vector{Tuple{String,String,String}}=[("Stress", "XX", "Stress_XX")],
)
    ts = collect(LinRange(0.0, t_end, n_steps + 1))
    vs = collect(range(0.0, peak; length=n_steps + 1))
    target_specs = [
        Dict{String,Any}(
            "name" => tname,
            "kind" => tkind,
            "direction" => tdir,
            "unit" => "",
            "values" => ones(length(ts)),
            "factors" => ones(length(ts)),
            "slope_factors" => fill(NaN, length(ts)),
            "has_factor_col" => false,
        )
        for (tkind, tdir, tname) in targets
    ]
    return Dict{String,Any}(
        "_name" => name,
        "_sheetname" => name,
        "Geometry" => Dict{String,Any}(
            "nels" => copy(nels),
            "dimensions" => copy(dims),
            "interpolation_order" => 1,
            "element_type" => "hypercube",
            "is_2d" => is_2d,
            "dropped_axis" => dropped_axis,
            "kept_axes" => copy(kept_axes),
        ),
        "Runtime" => Dict{String,Any}(
            "num_simsteps" => n_steps,
            "start_timestep" => nothing,
            "max_timestep" => nothing,
            "min_timestep" => 1e-8,
            "max_halvings" => 12,
            "timestep_increase_factor" => 1.1,
            "newton_max_iters" => 25,
            "newton_tol" => 1e-9,
            "error_factor" => 1.0,
            "slope_error_factor" => 0.0,
            "penalty_value" => 1e9,
            "adaptive_timestep" => true,
            "boundary_handling" => boundary_handling,
            "allow_lateral_contraction_x" => allow_lateral[1],
            "allow_lateral_contraction_y" => allow_lateral[2],
            "allow_lateral_contraction_z" => allow_lateral[3],
            "is_plane_stress" => is_plane_stress,
            "solver" => solver,
        ),
        "inputs" => ["Input"],
        "outputs" => [t[3] for t in targets],
        "_input_spec" => Dict(
            "name" => "Input",
            "kind" => control,
            "direction" => uppercase(face_normal_axis * (load_case == "normal" ? "" : load_component)),
            "unit" => "",
            "values" => Float64.(vs),
            "header" => "$control $face_normal_axis",
        ),
        "_target_specs" => target_specs,
        "_loaded_data" => DataFrame(Time=ts),
        "total_time" => t_end,
        "first_time_step" => ts[2],
        "raw_time_points" => Float64.(ts),
        "load_case" => load_case,
        "face_normal_axis" => face_normal_axis,
        "load_component" => load_component,
        "control" => control,
    )
end

@testset "1.1 TOML save_best_params & directory collision" begin
    mktempdir() do dir
        state = OptimizationState()
        cfg = Dict{String,Any}(
            "_parameter_rows" => [
                Dict("name" => "E"),
                Dict("name" => "nu"),
                Dict("name" => "bad_inf"),
                Dict("name" => "bad_ninf"),
            ],
        )
        p = Dict{String,Float64}("E" => 1000.0, "nu" => NaN, "bad_inf" => Inf, "bad_ninf" => -Inf)
        path = joinpath(dir, "best_parameters.toml")
        save_best_params(state, path, p, NaN, cfg)
        parsed = TOML.parsefile(path)
        @test isnan(parsed["_BestErrorVal"])
        @test parsed["E"] ≈ 1000.0
        @test isnan(parsed["nu"])
        @test isinf(parsed["bad_inf"]) && parsed["bad_inf"] > 0
        @test isinf(parsed["bad_ninf"]) && parsed["bad_ninf"] < 0
        @test parsed["_CopyPasteValues"] isa String

        # Directory collision avoidance
        run1 = joinpath(dir, "results_optim_20260101T000000_running")
        mkpath(run1)
        f1, stamp = FerriteMaterialFitter.finalize_run_results_dir(run1, "optim", "20260101T000000")
        @test isdir(f1)
        # Simulate same-second second run colliding with f1
        write(joinpath(f1, "keep.txt"), "ok")
        run2 = joinpath(dir, "results_optim_20260101T000000_running")
        mkpath(run2)
        base_collision = joinpath(dir, "results_optim_20260101T000000_$(stamp)")
        mkpath(base_collision)
        f2, _ = FerriteMaterialFitter.finalize_run_results_dir(run2, "optim", "20260101T000000")
        @test f2 != base_collision
        @test isfile(joinpath(f1, "keep.txt"))
    end
end

@testset "1.2 Constitutive postprocessing dt=0 and VTK full history" begin
    detrez_builder(p) = FerriteMaterialFitter._wrap_material_2d(
        VEPD_Detrez2010(p["E"], p["nu"], p["R0"], p["Q"], p["b"], p["alpha"], p["beta"], p["N_ab"], p["mu_ab"], [p["G1"]], [p["tau1"]]),
        p,
    )
    p_detrez = Dict(
        "E" => 25000.0, "nu" => 0.38, "R0" => 1200.0, "Q" => 1500.0, "b" => 15.0,
        "alpha" => 0.5, "beta" => 4.7, "N_ab" => 2.5, "mu_ab" => 300.0,
        "G1" => 1000.0, "tau1" => 10.0,
    )
    exp3 = _make_synthetic_exp(; control="Strain", peak=0.05, n_steps=5, nels=[1, 1, 1], solver="fe")
    exp_qp = _make_synthetic_exp(; control="Strain", peak=0.05, n_steps=5, nels=[1, 1, 1], solver="qp")
    mcfg = Dict("Model" => Dict("Geometry" => exp3["Geometry"]))
    t_fe, _, out_fe, diag_fe = run_simulation(p_detrez, exp3, mcfg, detrez_builder, default_build_fe_setup; return_diagnostics=true)
    t_qp, _, out_qp = run_simulation(p_detrez, exp_qp, mcfg, detrez_builder, default_build_fe_setup)
    @test out_fe["Stress_XX"][end] ≈ out_qp["Stress_XX"][end] rtol = 1e-4

    mktempdir() do dir
        export_simulation_vtk(dir, "detrez_3d", diag_fe; vtk_mode="full")
        @test isfile(joinpath(dir, "BestFit_ParaView_detrez_3d.pvd"))
        @test isdir(joinpath(dir, "vtu_detrez_3d"))
    end
end

@testset "1.3 allow_lateral_contraction = false never clamps loaded face" begin
    builder(p) = Hooke(p["E"], p["nu"])
    p = Dict("E" => 100.0, "nu" => 0.3)
    for bh in ("minimal_anchor", "full_clamp"), lc in ("normal", "simple_shear", "shear"), ctl in ("Force", "Stress")
        comp = lc == "normal" ? "x" : "y"
        tdir = lc == "normal" ? "X" : "Y"
        exp = _make_synthetic_exp(;
            load_case=lc, control=ctl, face_normal_axis="x", load_component=comp,
            peak=1.0, n_steps=4, nels=[2, 2, 2], boundary_handling=bh,
            allow_lateral=(false, false, false),
            targets=[("Disp", tdir, "Disp_$tdir")],
        )
        mcfg = Dict("Model" => Dict("Geometry" => exp["Geometry"]))
        _, _, out = run_simulation(p, exp, mcfg, builder, default_build_fe_setup)
        @test isfinite(out["Disp_$tdir"][end])
        @test out["Disp_$tdir"][end] > 1e-4
    end
end

@testset "1.4 2D registry, thickness preservation, 3D override, nonlinear out-of-plane & VTK" begin
    # All non-Hooke models support 2D via PlaneStrain/PlaneStress (except AT + PlaneStress)
    neo_b = FerriteMaterialFitter.MATERIAL_MODEL_REGISTRY["neohooke"]["builder"]
    @test neo_b(Dict("E" => 100.0, "nu" => 0.3, "is_2d" => 1.0, "is_plane_stress" => 1.0)) isa PlaneStress
    @test neo_b(Dict("E" => 100.0, "nu" => 0.3, "is_2d" => 1.0, "is_plane_stress" => 0.0)) isa PlaneStrain

    j2_b = FerriteMaterialFitter.MATERIAL_MODEL_REGISTRY["j2plasticity"]["builder"]
    @test j2_b(Dict("E" => 100.0, "nu" => 0.3, "sigma0" => 5.0, "H" => 10.0, "is_2d" => 1.0, "is_plane_stress" => 1.0)) isa PlaneStress

    moa_b = FerriteMaterialFitter.MATERIAL_MODEL_REGISTRY["vevpmoammm"]["builder"]
    moa_p = Dict(
        "order" => 1.0, "KK_inf" => 1000.0, "GG_inf" => 100.0, "alpha" => 1.0, "nu_p" => 0.3,
        "eta" => 1.0, "p_exp" => 1.0, "sigmac0" => 10.0, "hc1" => 1.0, "hc2" => 1.0, "hcexp" => 1.0,
        "sigmat0" => 10.0, "ht1" => 1.0, "ht2" => 1.0, "htexp" => 1.0, "hb0" => 1.0, "hb1" => 1.0, "hb2" => 1.0,
        "KK1" => 10.0, "k1" => 0.1, "GG1" => 5.0, "g1" => 0.2,
        "is_2d" => 1.0, "is_plane_stress" => 0.0,
    )
    @test moa_b(moa_p) isa PlaneStrain

    at_b = FerriteMaterialFitter.MATERIAL_MODEL_REGISTRY["vevpzhao2021at"]["builder"]
    at_p = Dict(
        "muE" => 100.0, "kappa" => 1000.0, "NV" => 6.0, "muVe" => 50.0, "muVN" => 10.0,
        "tauHat1" => 0.1, "tauHatN" => 10.0, "m1" => 1.0, "mN" => 1.0,
        "taucut1" => 0.01, "taucutN" => 0.1, "muV" => 5.0,
        "is_2d" => 1.0, "is_plane_stress" => 1.0,
    )
    @test_throws ArgumentError at_b(at_p)

    # Physical thickness preservation when nels drops Z
    geom_2d = Dict{String,Any}("dimensions" => [10.0, 10.0, 2.5], "nels" => [4, 4, 0])
    analyze_2d_geometry!(geom_2d, "test")
    @test geom_2d["is_2d"] == true
    @test geom_2d["dimensions"][3] ≈ 2.5

    # Sheet overriding 2D back to 3D
    geom_override = deepcopy(geom_2d)
    geom_override["nels"] = [4, 4, 2]
    analyze_2d_geometry!(geom_override, "sheet"; overridden_keys=Set(["num_elements"]))
    @test geom_override["is_2d"] == false

    # 2D Force control with thickness=2.5 vs thickness=1.0
    p_neo = Dict("E" => 100.0, "nu" => 0.3)
    exp_t1 = _make_synthetic_exp(;
        control="Force", peak=2.0, n_steps=4, dims=[1.0, 1.0, 1.0], nels=[2, 2, 1],
        is_2d=true, dropped_axis=3, kept_axes=[1, 2], is_plane_stress=true,
        targets=[("Disp", "X", "Disp_X"), ("Stress", "XX", "Stress_XX"), ("Strain", "ZZ", "Strain_ZZ")],
    )
    exp_t25 = _make_synthetic_exp(;
        control="Force", peak=5.0, n_steps=4, dims=[1.0, 1.0, 2.5], nels=[2, 2, 1],
        is_2d=true, dropped_axis=3, kept_axes=[1, 2], is_plane_stress=true,
        targets=[("Disp", "X", "Disp_X"), ("Stress", "XX", "Stress_XX"), ("Strain", "ZZ", "Strain_ZZ")],
    )
    mcfg1 = Dict("Model" => Dict("Geometry" => exp_t1["Geometry"]))
    mcfg25 = Dict("Model" => Dict("Geometry" => exp_t25["Geometry"]))
    _, _, out_t1 = run_simulation(p_neo, exp_t1, mcfg1, neo_b, default_build_fe_setup)
    _, _, out_t25, diag_t25 = run_simulation(p_neo, exp_t25, mcfg25, neo_b, default_build_fe_setup; return_diagnostics=true)
    @test out_t1["Disp_X"][end] ≈ out_t25["Disp_X"][end] rtol = 1e-6
    @test out_t1["Stress_XX"][end] ≈ out_t25["Stress_XX"][end] rtol = 1e-6
    # Finite-strain PlaneStress NeoHooke VTK export works (Tensor{2,2} promotion)
    mktempdir() do dir
        export_simulation_vtk(dir, "neo2d", diag_t25; vtk_mode="final")
        @test isfile(joinpath(dir, "BestFit_ParaView_neo2d.vtu"))
    end

    # 2D PlaneStrain NeoHooke finite-strain sigma_zz matches 3D constrained-Z tension
    exp_2d_ps = _make_synthetic_exp(;
        control="Strain", peak=0.2, n_steps=5, dims=[1.0, 1.0, 1.0], nels=[1, 1, 1],
        is_2d=true, dropped_axis=3, kept_axes=[1, 2], is_plane_stress=false,
        allow_lateral=(true, true, false),
        targets=[("Stress", "ZZ", "Stress_ZZ")],
    )
    exp_3d_ps = _make_synthetic_exp(;
        control="Strain", peak=0.2, n_steps=5, dims=[1.0, 1.0, 1.0], nels=[1, 1, 1],
        allow_lateral=(true, true, false),
        targets=[("Stress", "ZZ", "Stress_ZZ")],
    )
    _, _, out_2d_ps = run_simulation(p_neo, exp_2d_ps, Dict("Model" => Dict("Geometry" => exp_2d_ps["Geometry"])), neo_b, default_build_fe_setup)
    _, _, out_3d_ps = run_simulation(p_neo, exp_3d_ps, Dict("Model" => Dict("Geometry" => exp_3d_ps["Geometry"])), neo_b, default_build_fe_setup)
    @test out_2d_ps["Stress_ZZ"][end] ≈ out_3d_ps["Stress_ZZ"][end] rtol = 1e-6
end

@testset "1.5, 2.3, 2.4 Objective function, fixed-grid, NaN & penalty nudge" begin
    ts = collect(LinRange(0.0, 1.0, 11))
    exp = _make_synthetic_exp(; n_steps=10)
    spec = exp["_target_specs"][1]
    spec["values"] = copy(ts) # y = t
    spec["values"][5] = NaN   # single missing cell
    spec["factors"] = ones(11)

    # Non-NaN error despite single NaN experimental cell
    err_ok = compute_target_error(ts, ts, spec, exp)
    @test isfinite(err_ok) && err_ok < 1e-12

    # All-NaN simulation returns Inf (not 0.0)
    @test isinf(compute_target_error(ts, fill(NaN, 11), spec, exp))

    # Fixed grid invariant to adaptive step density
    ts_dense = vcat(collect(LinRange(0.0, 0.2, 51)), collect(LinRange(0.25, 1.0, 8)))
    sim_dense = [t + 0.1 * (t < 0.2 ? 1.0 : 0.0) for t in ts_dense]
    ts_coarse = collect(LinRange(0.0, 1.0, 11))
    sim_coarse = [t + 0.1 * (t < 0.2 ? 1.0 : 0.0) for t in ts_coarse]
    spec["values"] = copy(ts)
    e_dense = compute_target_error(ts_dense, sim_dense, spec, exp)
    e_coarse = compute_target_error(ts_coarse, sim_coarse, spec, exp)
    @test e_dense ≈ e_coarse rtol = 1e-12

    # Mask leakage check: factor=0 at i=1..5, factor=1 at i=6..11
    spec["factors"] = [i <= 5 ? 0.0 : 1.0 for i in 1:11]
    sim_noisy_masked = [i <= 5 ? 100.0 : ts[i] for i in 1:11]
    @test compute_target_error(ts, sim_noisy_masked, spec, exp) < 1e-12

    # Poisson t=0 initializes to NaN in FE and QP
    hooke_b(p) = Hooke(p["E"], p["nu"])
    exp_p_fe = _make_synthetic_exp(; control="Strain", peak=0.01, targets=[("Poisson", "XY", "Poisson_XY")])
    exp_p_qp = _make_synthetic_exp(; control="Strain", peak=0.01, solver="qp", targets=[("Poisson", "XY", "Poisson_XY")])
    _, _, out_p_fe = run_simulation(Dict("E" => 100.0, "nu" => 0.3), exp_p_fe, Dict("Model" => Dict("Geometry" => exp_p_fe["Geometry"])), hooke_b, default_build_fe_setup)
    _, _, out_p_qp = run_simulation(Dict("E" => 100.0, "nu" => 0.3), exp_p_qp, Dict("Model" => Dict("Geometry" => exp_p_qp["Geometry"])), hooke_b, default_build_fe_setup)
    @test isnan(out_p_fe["Poisson_XY"][1])
    @test isnan(out_p_qp["Poisson_XY"][1])
end

@testset "1.6, 3.3, 3.7 Header parser & workbook edge cases" begin
    @test canonical_quantity_name("Shear Stress XY")["name"] == "Stress_XY"
    @test canonical_quantity_name("Transverse Strain Y")["name"] == "Strain_Y"
    @test canonical_quantity_name("Load Disp X")["name"] == "Disp_X"
    @test canonical_quantity_name("Index / s") === nothing
    m_sxs = canonical_quantity_name("Strain X / s")
    @test m_sxs["name"] == "Strain_X" && m_sxs["unit"] == "s"
    m_c = canonical_quantity_name("Cauchy xx / MPa")
    @test m_c["name"] == "Stress_XX" && m_c["unit"] == "MPa"
    @test canonical_quantity_name("Nominal Stress X")["kind"] == "NominalStress"
    @test canonical_quantity_name("Engineering Strain X")["kind"] == "Strain"

    mktempdir() do dir
        path = joinpath(dir, "edge.xlsx")
        XLSX.openxlsx(path; mode="w") do xf
            cfg = xf[1]
            XLSX.rename!(cfg, "config")
            cfg[XLSX.CellRef(1, 1)] = "Setting"; cfg[XLSX.CellRef(1, 2)] = "Value"; cfg[XLSX.CellRef(1, 4)] = "Tab-overwritable"
            cfg[XLSX.CellRef(2, 1)] = "method"; cfg[XLSX.CellRef(2, 2)] = "particleswarm"; cfg[XLSX.CellRef(2, 4)] = false
            cfg[XLSX.CellRef(3, 1)] = "num_simsteps"; cfg[XLSX.CellRef(3, 2)] = 8; cfg[XLSX.CellRef(3, 4)] = false

            XLSX.addsheet!(xf, "Hooke")
            mh = xf["Hooke"]
            for (c, h) in enumerate(["ID", "Parameters", "Lower bound", "Initial value", "Upper bound", "Type"])
                mh[XLSX.CellRef(1, c)] = h
            end
            mh[XLSX.CellRef(2, 1)] = 1; mh[XLSX.CellRef(2, 2)] = "E"; mh[XLSX.CellRef(2, 3)] = 50.0; mh[XLSX.CellRef(2, 4)] = 100.0; mh[XLSX.CellRef(2, 5)] = 200.0; mh[XLSX.CellRef(2, 6)] = "default"
            mh[XLSX.CellRef(3, 1)] = 2; mh[XLSX.CellRef(3, 2)] = "nu"; mh[XLSX.CellRef(3, 3)] = 0.1; mh[XLSX.CellRef(3, 4)] = 0.3; mh[XLSX.CellRef(3, 5)] = 0.45; mh[XLSX.CellRef(3, 6)] = "default"

            XLSX.addsheet!(xf, "exp1")
            sh = xf["exp1"]
            # Settings ABOVE header row: supported overrides apply (even if config had a legacy 4th column);
            # global-only settings emit a warning and are ignored.
            sh[XLSX.CellRef(1, 1)] = "num_simsteps"; sh[XLSX.CellRef(1, 2)] = 99
            sh[XLSX.CellRef(2, 1)] = "method"; sh[XLSX.CellRef(2, 2)] = "neldermead"
            sh[XLSX.CellRef(3, 1)] = "Time / s"
            sh[XLSX.CellRef(3, 2)] = "Strain X"
            sh[XLSX.CellRef(3, 3)] = "factor"
            sh[XLSX.CellRef(3, 4)] = "slope_factor"
            sh[XLSX.CellRef(3, 5)] = "Stress X"
            sh[XLSX.CellRef(3, 6)] = "Stress X"
            sh[XLSX.CellRef(4, 2)] = "INPUT"
            sh[XLSX.CellRef(4, 5)] = "TARGET"
            sh[XLSX.CellRef(4, 6)] = "TARGET"
            # Duplicate t=0 row + slope-active row
            times = [0.0, 0.0, 0.5, 1.0]
            for (i, t) in enumerate(times)
                r = 4 + i
                sh[XLSX.CellRef(r, 1)] = t
                sh[XLSX.CellRef(r, 2)] = 0.01 * t
                sh[XLSX.CellRef(r, 3)] = 0.0
                sh[XLSX.CellRef(r, 4)] = 1.0
                sh[XLSX.CellRef(r, 5)] = 1.0 * t
                sh[XLSX.CellRef(r, 6)] = 2.0 * t
            end
        end

        config = load_config(path)
        @test config["Optimization"]["method"] == "ParticleSwarm"
        exp = parse_experiment_sheet(path, "exp1", config)
        @test exp["Runtime"]["num_simsteps"] == 99  # supported setting overrides even if legacy col 4 was false
        @test any(w -> occursin("global-only", w), exp["_warnings"])
        @test exp["first_time_step"] ≈ 0.5         # duplicate t=0 skipped
        @test length(exp["_target_specs"]) == 2    # [factor][slope_factor][target] kept + duplicate disambiguated
        @test exp["_target_specs"][1]["name"] != exp["_target_specs"][2]["name"]
    end
end

@testset "2.1, 2.2, 2.5 Engineering shear, Cauchy vs NominalStress, Transverse Disp/Force" begin
    hooke_b(p) = Hooke(p["E"], p["nu"])
    neo_b(p) = NeoHooke(p["E"], p["nu"])

    # 2.1 Engineering shear round-trip on 1x1x1
    p_h = Dict("E" => 100.0, "nu" => 0.3)
    G = 100.0 / (2 * (1 + 0.3))
    exp_sh = _make_synthetic_exp(;
        load_case="simple_shear", control="Strain", face_normal_axis="x", load_component="y",
        peak=0.04, n_steps=4, nels=[1, 1, 1],
        targets=[("Strain", "XY", "Strain_XY"), ("Stress", "XY", "Stress_XY")],
    )
    _, _, out_sh = run_simulation(p_h, exp_sh, Dict("Model" => Dict("Geometry" => exp_sh["Geometry"])), hooke_b, default_build_fe_setup)
    @test out_sh["Strain_XY"][end] ≈ 0.04 rtol = 1e-6
    @test out_sh["Stress_XY"][end] ≈ G * 0.04 rtol = 1e-6

    # 2.2 Finite-strain Cauchy stress control (NeoHooke FE == QP, sigma_out == sigma_target)
    p_neo = Dict("E" => 100.0, "nu" => 0.3)
    exp_c_fe = _make_synthetic_exp(;
        control="Stress", peak=30.0, n_steps=8, nels=[2, 2, 2], solver="fe",
        targets=[("Stress", "XX", "Stress_XX"), ("NominalStress", "XX", "Nom_XX"), ("Force", "X", "Force_X"), ("Disp", "X", "Disp_X")],
    )
    exp_c_qp = _make_synthetic_exp(;
        control="Stress", peak=30.0, n_steps=8, nels=[2, 2, 2], solver="qp",
        targets=[("Stress", "XX", "Stress_XX"), ("NominalStress", "XX", "Nom_XX"), ("Force", "X", "Force_X"), ("Disp", "X", "Disp_X")],
    )
    _, _, out_c_fe = run_simulation(p_neo, exp_c_fe, Dict("Model" => Dict("Geometry" => exp_c_fe["Geometry"])), neo_b, default_build_fe_setup)
    _, _, out_c_qp = run_simulation(p_neo, exp_c_qp, Dict("Model" => Dict("Geometry" => exp_c_qp["Geometry"])), neo_b, default_build_fe_setup)
    @test out_c_fe["Stress_XX"][end] ≈ 30.0 rtol = 1e-4
    @test out_c_qp["Stress_XX"][end] ≈ 30.0 rtol = 1e-6
    @test out_c_fe["Disp_X"][end] ≈ out_c_qp["Disp_X"][end] rtol = 1e-4
    @test out_c_fe["Force_X"][end] ≈ out_c_qp["Force_X"][end] rtol = 1e-4
    @test out_c_fe["Force_X"][end] < 30.0 # deformed area shrank under tension

    # NominalStress control: P_xx == 30.0, sigma_xx > 30.0
    exp_n_fe = _make_synthetic_exp(;
        control="NominalStress", peak=30.0, n_steps=8, nels=[1, 1, 1], solver="fe",
        targets=[("Stress", "XX", "Stress_XX"), ("NominalStress", "XX", "Nom_XX")],
    )
    _, _, out_n_fe = run_simulation(p_neo, exp_n_fe, Dict("Model" => Dict("Geometry" => exp_n_fe["Geometry"])), neo_b, default_build_fe_setup)
    @test out_n_fe["Nom_XX"][end] ≈ 30.0 rtol = 1e-4
    @test out_n_fe["Stress_XX"][end] > 35.0

    # 2.5 Transverse Disp & Force (positive-tension convention, FE == QP)
    exp_tr_fe = _make_synthetic_exp(;
        control="Strain", peak=0.01, n_steps=4, nels=[2, 2, 2], dims=[2.0, 3.0, 4.0],
        allow_lateral=(true, true, false), solver="fe",
        targets=[("Disp", "Y", "Disp_Y"), ("Force", "Z", "Force_Z")],
    )
    exp_tr_qp = _make_synthetic_exp(;
        control="Strain", peak=0.01, n_steps=4, nels=[2, 2, 2], dims=[2.0, 3.0, 4.0],
        allow_lateral=(true, true, false), solver="qp",
        targets=[("Disp", "Y", "Disp_Y"), ("Force", "Z", "Force_Z")],
    )
    _, _, ofe = run_simulation(p_h, exp_tr_fe, Dict("Model" => Dict("Geometry" => exp_tr_fe["Geometry"])), hooke_b, default_build_fe_setup)
    _, _, oqp = run_simulation(p_h, exp_tr_qp, Dict("Model" => Dict("Geometry" => exp_tr_qp["Geometry"])), hooke_b, default_build_fe_setup)
    @test ofe["Disp_Y"][end] ≈ oqp["Disp_Y"][end] rtol = 1e-6
    @test ofe["Force_Z"][end] ≈ oqp["Force_Z"][end] rtol = 1e-6
    @test ofe["Force_Z"][end] > 0.1
end

@testset "3.2, 3.4, 3.5, 3.6, 4 Formulas, preview_only, empty targets/names, cache invalidation" begin
    # Topological sort in reverse row order
    cfg = Dict{String,Any}(
        "Parameters" => Dict(
            "base" => Dict("start" => 5.0, "type" => "default"),
            "tau1" => Dict("start" => 0.0, "type" => "set by"),
            "tau2" => Dict("start" => 0.0, "type" => "set by"),
        ),
        "Formulas" => Dict("tau1" => "tau2 * 2", "tau2" => "base + 1"),
        "_parameter_rows" => [
            Dict("name" => "tau1", "type" => "set by"),
            Dict("name" => "tau2", "type" => "set by"),
            Dict("name" => "base", "type" => "default"),
        ],
    )
    _compile_formulas!(cfg)
    p = Dict("base" => 5.0, "tau1" => 0.0, "tau2" => 0.0)
    apply_formulas!(p, cfg)
    @test p["tau2"] ≈ 6.0
    @test p["tau1"] ≈ 12.0

    # Cycle and unknown symbol fail fast
    cfg_cyc = Dict{String,Any}(
        "Parameters" => Dict("a" => Dict(), "b" => Dict()),
        "Formulas" => Dict("a" => "b + 1", "b" => "a + 1"),
    )
    @test_throws ErrorException _compile_formulas!(cfg_cyc)

    cfg_unk = Dict{String,Any}(
        "Parameters" => Dict("a" => Dict()),
        "Formulas" => Dict("a" => "missing_param + 1"),
    )
    @test_throws ErrorException _compile_formulas!(cfg_unk)

    # preview_only preserves existing output files & empty targets don't crash
    mktempdir() do dir
        keep_csv = joinpath(dir, "BestFit_SimulationData_exp.csv")
        write(keep_csv, "existing")
        exp_empty = _make_synthetic_exp(; targets=Tuple{String,String,String}[])
        cfg_vis = Dict{String,Any}(
            "Output" => Dict("save_plots" => true, "save_csv" => true, "save_vtk" => true, "save_input_plots" => true),
            "Model" => Dict("Geometry" => exp_empty["Geometry"]),
        )
        export_and_plot_results(cfg_vis, Dict[exp_empty], Dict("E" => 100.0, "nu" => 0.3), p -> Hooke(p["E"], p["nu"]), default_build_fe_setup, dir;
            cached_results=Dict("exp" => (Float64[0.0, 1.0], Float64[0.0, 0.01], Dict{String,Vector{Float64}}())),
            show_plot=false, preview_only=true)
        @test read(keep_csv, String) == "existing"
        @test !isfile(joinpath(dir, "BestFit_Overview.png"))

        # Empty targets exporting without preview_only also must not crash
        export_and_plot_results(cfg_vis, Dict[exp_empty], Dict("E" => 100.0, "nu" => 0.3), p -> Hooke(p["E"], p["nu"]), default_build_fe_setup, dir;
            cached_results=Dict("exp" => (Float64[0.0, 1.0], Float64[0.0, 0.01], Dict{String,Vector{Float64}}())),
            show_plot=false, preview_only=false)
        @test !isfile(joinpath(dir, "BestFit_Overview.png"))
    end

    # Empty active optimization names runs cleanly without optimizer crash
    mktempdir() do dir
        path = joinpath(dir, "fixed_only.xlsx")
        XLSX.openxlsx(path; mode="w") do xf
            cfg_s = xf[1]; XLSX.rename!(cfg_s, "config")
            cfg_s[XLSX.CellRef(1, 1)] = "Setting"; cfg_s[XLSX.CellRef(1, 2)] = "Value"
            cfg_s[XLSX.CellRef(2, 1)] = "save_plots"; cfg_s[XLSX.CellRef(2, 2)] = false
            cfg_s[XLSX.CellRef(3, 1)] = "save_input_plots"; cfg_s[XLSX.CellRef(3, 2)] = false
            cfg_s[XLSX.CellRef(4, 1)] = "save_vtk"; cfg_s[XLSX.CellRef(4, 2)] = false

            XLSX.addsheet!(xf, "Hooke")
            mh = xf["Hooke"]
            for (c, h) in enumerate(["ID", "Parameters", "Lower bound", "Initial value", "Upper bound", "Type"])
                mh[XLSX.CellRef(1, c)] = h
            end
            mh[XLSX.CellRef(2, 1)] = 1; mh[XLSX.CellRef(2, 2)] = "E"; mh[XLSX.CellRef(2, 4)] = 100.0; mh[XLSX.CellRef(2, 6)] = "fixed"
            mh[XLSX.CellRef(3, 1)] = 2; mh[XLSX.CellRef(3, 2)] = "nu"; mh[XLSX.CellRef(3, 4)] = 0.3; mh[XLSX.CellRef(3, 6)] = "fixed"

            XLSX.addsheet!(xf, "ten")
            sh = xf["ten"]
            sh[XLSX.CellRef(1, 1)] = "Time"; sh[XLSX.CellRef(1, 2)] = "Strain_X"; sh[XLSX.CellRef(1, 3)] = "Stress_X"
            sh[XLSX.CellRef(2, 2)] = "INPUT"; sh[XLSX.CellRef(2, 3)] = "TARGET"
            for (i, t) in enumerate(LinRange(0.0, 1.0, 5))
                sh[XLSX.CellRef(2 + i, 1)] = t
                sh[XLSX.CellRef(2 + i, 2)] = 0.01 * t
                sh[XLSX.CellRef(2 + i, 3)] = 1.0 * t
            end
        end
        best_err, best_p = run_optimization(path)
        @test isfinite(best_err) && best_err < 1e-8
        @test isempty(best_p)
    end

    # calibrate_qp_solver! detects FE failure even when QP completes
    exp_fail = _make_synthetic_exp(; control="Strain", peak=0.5, n_steps=5, solver="qp_checked",
        targets=[("Stress", "XX", "Stress_XX")])
    exp_fail["Runtime"]["newton_max_iters"] = 0
    bad_fe_builder(p) = Hooke(p["E"], p["nu"])
    cfg_cal = Dict("Parameters" => Dict("E" => Dict("start" => 100.0), "nu" => Dict("start" => 0.3)), "Model" => Dict("Geometry" => exp_fail["Geometry"]))
    # Wait: with newton_max_iters=0, FE fails on step 1 unless initial residual==0; use NeoHooke where initial guess u=0 has non-zero residual
    exp_fail["Runtime"]["newton_max_iters"] = 1
    exp_fail["Runtime"]["adaptive_timestep"] = false
    calibrate_qp_solver!(Dict[exp_fail], cfg_cal, p -> NeoHooke(p["E"], p["nu"]), default_build_fe_setup, OptimizationState())
    @test exp_fail["Runtime"]["solver"] == "fe"

    # FE setup cache invalidates when geometry changes
    exp_cache = _make_synthetic_exp(; control="Strain", peak=0.01, n_steps=2, nels=[1, 1, 1])
    run_simulation(Dict("E" => 100.0, "nu" => 0.3), exp_cache, Dict("Model" => Dict("Geometry" => exp_cache["Geometry"])), p -> Hooke(p["E"], p["nu"]), default_build_fe_setup)
    k1 = exp_cache["_cached_fe_setup"][1]
    exp_cache["Geometry"]["nels"] = [2, 2, 2]
    run_simulation(Dict("E" => 100.0, "nu" => 0.3), exp_cache, Dict("Model" => Dict("Geometry" => exp_cache["Geometry"])), p -> Hooke(p["E"], p["nu"]), default_build_fe_setup)
    @test exp_cache["_cached_fe_setup"][1] != k1

    # Blank Initial value validation on material sheet
    mktempdir() do dir
        function _write_mat_wb(filename, row_type, lo, init_v, hi)
            p = joinpath(dir, filename)
            XLSX.openxlsx(p, mode="w") do xf
                sh = xf[1]; XLSX.rename!(sh, "config")
                sh[XLSX.CellRef(1, 1)] = "Setting"; sh[XLSX.CellRef(1, 2)] = "Value"
                XLSX.addsheet!(xf, "Hooke")
                mh = xf["Hooke"]
                for (c, h) in enumerate(["ID", "Parameters", "Lower bound", "Initial value", "Upper bound", "Type"])
                    mh[XLSX.CellRef(1, c)] = h
                end
                mh[XLSX.CellRef(2, 1)] = 1; mh[XLSX.CellRef(2, 2)] = "E"
                isnothing(lo) || (mh[XLSX.CellRef(2, 3)] = lo)
                isnothing(init_v) || (mh[XLSX.CellRef(2, 4)] = init_v)
                isnothing(hi) || (mh[XLSX.CellRef(2, 5)] = hi)
                mh[XLSX.CellRef(2, 6)] = row_type
                mh[XLSX.CellRef(3, 1)] = 2; mh[XLSX.CellRef(3, 2)] = "nu"
                mh[XLSX.CellRef(3, 3)] = 0.0; mh[XLSX.CellRef(3, 4)] = 0.3; mh[XLSX.CellRef(3, 5)] = 0.49
                mh[XLSX.CellRef(3, 6)] = "fixed"
            end
            return p
        end

        @test_throws ErrorException load_config(_write_mat_wb("fixed_blank.xlsx", "fixed", 0.0, nothing, 100.0))
        @test_throws ErrorException load_config(_write_mat_wb("default_missing_hi.xlsx", "default", 10.0, nothing, nothing))
        cfg_mid = load_config(_write_mat_wb("default_midpoint.xlsx", "default", 100.0, nothing, 300.0))
        @test cfg_mid["Parameters"]["E"]["start"] == 200.0
    end
end

@testset "Enforce column and checkpoint stepping (FE & QP)" begin
    mktempdir() do dir
        wb = joinpath(dir, "enforce_test.xlsx")
        # Sharp triangular peak at t = 0.505; with num_simsteps = 4 (dt = 0.25) and first_step = 0.05,
        # un-enforced stepping goes 0.0 -> 0.05 -> 0.30 -> 0.55 -> 0.80 -> 1.0 and skips t = 0.505!
        # Also include an enforced row at t = 1.5 with factor = 0 (past truncated total_time = 1.0).
        XLSX.openxlsx(wb; mode="w") do xf
            cfg = xf[1]; XLSX.rename!(cfg, "config")
            cfg[1, 1:2] = ["Setting", "Value"]
            cfg[2, 1:2] = ["num_simsteps", 4]
            cfg[3, 1:2] = ["start_timestep", 0.25]
            cfg[4, 1:2] = ["max_timestep", 0.25]
            cfg[5, 1:2] = ["timestep_increase_factor", 1.1]

            mat = XLSX.addsheet!(xf, "Hooke")
            mat[1, 1:6] = ["ID", "Parameters", "Lower bound", "Initial value", "Upper bound", "Type"]
            mat[2, 1:6] = [1, "E", 50.0, 100.0, 200.0, "fixed"]
            mat[3, 1:6] = [2, "nu", 0.1, 0.3, 0.45, "fixed"]

            exp = XLSX.addsheet!(xf, "unload")
            # Place Enforce after TARGET to verify column-position independence
            exp[1, 1:5] = ["Time", "Strain_X", "Factor", "Stress_XX", "Enforce"]
            exp[2, 1:5] = ["", "INPUT", "", "TARGET", ""]
            rows = [
                (0.0,   0.0,   1.0, 0.0,  false),
                (0.25,  0.005, 1.0, 0.5,  false),
                (0.50,  0.010, 1.0, 1.0,  true),
                (0.505, 0.050, 1.0, 5.0,  1),
                (0.51,  0.010, 1.0, 1.0,  "yes"),
                (1.0,   0.0,   1.0, 0.0,  0),
                (1.5,   0.0,   0.0, 0.0,  true), # past active total_time -> ignored
            ]
            for (i, r) in enumerate(rows)
                exp[2 + i, 1:5] = [r[1], r[2], r[3], r[4], r[5]]
            end
        end

        cfg = load_config(wb)
        exp_fe = parse_experiment_sheet(wb, "unload", cfg)
        @test exp_fe["total_time"] ≈ 1.0
        @test exp_fe["enforced_times"] ≈ [0.50, 0.505, 0.51]
        @test any(w -> occursin("ignored 1 enforced row", w), exp_fe["_warnings"])

        hooke_b(p) = Hooke(p["E"], p["nu"])
        p_h = Dict("E" => 100.0, "nu" => 0.3)
        t_fe, in_fe, out_fe = run_simulation(p_h, exp_fe, cfg["Model"], hooke_b, default_build_fe_setup)

        exp_qp = deepcopy(exp_fe)
        exp_qp["Runtime"]["solver"] = "qp"
        t_qp, in_qp, out_qp = run_simulation(p_h, exp_qp, cfg["Model"], hooke_b, default_build_fe_setup)

        for (ts, ins, outs) in ((t_fe, in_fe, out_fe), (t_qp, in_qp, out_qp))
            idx_peak = findfirst(t -> abs(t - 0.505) <= 1e-12, ts)
            @test !isnothing(idx_peak)
            @test ins[idx_peak] ≈ 0.050 atol = 1e-12
            @test outs["Stress_XX"][idx_peak] ≈ 5.0 rtol = 1e-5
            # Check that clipped 0.005 steps at 0.50 -> 0.505 -> 0.51 did NOT collapse next_dt!
            idx_after = findfirst(t -> abs(t - 0.51) <= 1e-12, ts)
            @test !isnothing(idx_after) && idx_after < length(ts)
            dt_after = ts[idx_after + 1] - ts[idx_after]
            @test dt_after > 0.15  # preserved unclipped dt (~0.25), not collapsed to 0.0055
        end
    end
end

@testset "Best re-evaluation modes (best_rescore & best_rerun)" begin
    @test FerriteMaterialFitter._parse_best_mode("best") == :stored
    @test FerriteMaterialFitter._parse_best_mode("best_prev") == :stored
    @test FerriteMaterialFitter._parse_best_mode("best_rescore") == :existing_csv
    @test FerriteMaterialFitter._parse_best_mode("best_prev_exist") == :existing_csv
    @test FerriteMaterialFitter._parse_best_mode("best_current") == :existing_csv
    @test FerriteMaterialFitter._parse_best_mode("best_rerun") == :rerun
    @test FerriteMaterialFitter._parse_best_mode("best_prev_rerun") == :rerun
    @test FerriteMaterialFitter._parse_best_mode("best_eval") == :rerun

    mktempdir() do dir
        wb = joinpath(dir, "best_modes.xlsx")
        # Target curve: at t=0.5 Stress_XX = 0.5 (matches E=100), at t=1.0 Stress_XX = 2.0 (matches E=200)
        # Current workbook sets Factor=0 at t=0.5 and Factor=1 at t=1.0 -> E=200 should win under current factors!
        XLSX.openxlsx(wb; mode="w") do xf
            cfg = xf[1]; XLSX.rename!(cfg, "config")
            cfg[1, 1:2] = ["Setting", "Value"]
            cfg[2, 1:2] = ["num_simsteps", 4]
            cfg[3, 1:2] = ["solver", "qp"]
            cfg[4, 1:2] = ["save_plots", false]
            cfg[5, 1:2] = ["save_input_plots", false]
            cfg[6, 1:2] = ["save_csv", false]
            cfg[7, 1:2] = ["save_vtk", false]

            mat = XLSX.addsheet!(xf, "Hooke")
            mat[1, 1:6] = ["ID", "Parameters", "Lower bound", "Initial value", "Upper bound", "Type"]
            mat[2, 1:6] = [1, "E", 50.0, 150.0, 300.0, "default"]
            mat[3, 1:6] = [2, "nu", 0.1, 0.3, 0.45, "fixed"]

            exp = XLSX.addsheet!(xf, "ten")
            exp[1, 1:4] = ["Time", "Strain_X", "Factor", "Stress_XX"]
            exp[2, 1:4] = ["", "INPUT", "", "TARGET"]
            exp[3, 1:4] = [0.0, 0.0,   0.0, 0.0]
            exp[4, 1:4] = [0.5, 0.005, 0.0, 0.5]
            exp[5, 1:4] = [1.0, 0.010, 1.0, 2.0]
        end

        # Run A: E=100, lower stored _BestErrorVal (0.01), but worse under current factors
        dir_a = joinpath(dir, "results_optim_20260101T000001_20260101T000002")
        mkpath(dir_a)
        write(joinpath(dir_a, "best_parameters.toml"), "_BestErrorVal = 0.01\nE = 100.0\nnu = 0.3\n")
        write(joinpath(dir_a, "BestFit_SimulationData_ten.csv"),
            "Time,Strain_X,Sim_Stress_XX,Exp_Stress_XX\n0.0,0.0,0.0,0.0\n0.5,0.005,0.5,0.5\n1.0,0.010,1.0,2.0\n")

        # Run B: E=200, higher stored _BestErrorVal (0.50), but exact match under current factors
        dir_b = joinpath(dir, "results_optim_20260101T000003_20260101T000004")
        mkpath(dir_b)
        write(joinpath(dir_b, "best_parameters.toml"), "_BestErrorVal = 0.50\nE = 200.0\nnu = 0.3\n")
        write(joinpath(dir_b, "BestFit_SimulationData_ten.csv"),
            "Time,Strain_X,Sim_Stress_XX,Exp_Stress_XX\n0.0,0.0,0.0,0.0\n0.5,0.005,1.0,0.5\n1.0,0.010,2.0,2.0\n")

        # Verify mismatch warning when CSV input/target differs from current workbook
        dir_stale = joinpath(dir, "results_optim_stale")
        mkpath(dir_stale)
        write(joinpath(dir_stale, "BestFit_SimulationData_ten.csv"),
            "Time,Strain_X,Sim_Stress_XX,Exp_Stress_XX\n0.0,0.0,0.0,0.0\n0.5,0.099,1.0,9.9\n1.0,0.099,2.0,9.9\n")
        cfg = load_config(wb)
        exps = load_experiments_for_config(wb, cfg)
        ok_stale, _, warns_stale, _ = FerriteMaterialFitter._rescore_candidate_from_csv(dir_stale, exps)
        @test ok_stale
        @test any(w -> occursin("CSV input", w), warns_stale)
        @test any(w -> occursin("CSV target", w), warns_stale)
        rm(dir_stale; recursive=true)

        # 1. mode="best" (stored) selects Run A (E=100)
        out_stored = run_optimization(wb; mode="best")
        p_stored = FerriteMaterialFitter.TOML.parsefile(joinpath(out_stored, "best_parameters.toml"))
        @test p_stored["E"] ≈ 100.0

        # 2. mode="best_rescore" (CSV re-scoring) selects Run B (E=200)
        out_exist = run_optimization(wb; mode="best_rescore")
        p_exist = FerriteMaterialFitter.TOML.parsefile(joinpath(out_exist, "best_parameters.toml"))
        @test p_exist["E"] ≈ 200.0

        # 3. mode="best_rerun" (full re-simulation) selects Run B (E=200) even without CSVs
        rm(joinpath(dir_a, "BestFit_SimulationData_ten.csv"))
        rm(joinpath(dir_b, "BestFit_SimulationData_ten.csv"))
        out_rerun = run_optimization(wb; mode="best_rerun")
        p_rerun = FerriteMaterialFitter.TOML.parsefile(joinpath(out_rerun, "best_parameters.toml"))
        @test p_rerun["E"] ≈ 200.0
    end
end
