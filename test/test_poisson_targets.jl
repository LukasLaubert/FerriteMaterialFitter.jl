using Test
using FerriteMaterialFitter
using FerriteMaterialFitter: run_simulation, default_build_fe_setup,
                             canonical_quantity_name, compute_experiment_error,
                             load_config, parse_experiment_sheet
using FerriteSolidMechanics: Hooke
using DataFrames
using XLSX

# Per-step Poisson TARGETs: sim_poisson = -lateral/axial strain vs reference ratios
const P_E = 100.0
const P_NU = 0.3
const P_STRAIN = 0.01

poisson_builder(p::Dict) = Hooke(p["E"], p["nu"])

function poisson_test_exp(; kind = "Poisson", direction = "XY", solver = "fe")
    axial = string(uppercase(direction)[1])
    ax = lowercase(axial)
    n = 10
    ts = collect(LinRange(0.0, 1.0, n + 1))
    vs = collect(range(0.0, P_STRAIN; length = n + 1))
    factors = ones(length(ts))
    factors[1] = 0.0  # mask the t=0 seed entry (axial strain is exactly 0 there)
    rt = Dict{String,Any}(
        "num_simsteps" => 10, "min_timestep" => 1e-8, "max_halvings" => 12,
        "timestep_increase_factor" => 1.1, "newton_max_iters" => 25, "newton_tol" => 1e-10,
        "adaptive_timestep" => true, "solver" => solver, "poisson_eps" => 1e-12,
        "allow_lateral_contraction_x" => true,
        "allow_lateral_contraction_y" => true,
        "allow_lateral_contraction_z" => true,
    )
    geom = Dict{String,Any}("nels" => [2, 2, 2], "dimensions" => [1.0, 1.0, 1.0],
                            "interpolation_order" => 1, "element_type" => "hypercube",
                            "is_2d" => false)
    Dict{String,Any}(
        "_name" => "poisson_$(direction)_$(solver)",
        "Geometry" => geom, "Runtime" => rt,
        "_input_spec" => Dict("name" => "in", "kind" => "Strain",
            "direction" => axial, "unit" => "",
            "values" => Float64.(vs), "header" => "Strain X"),
        "_target_specs" => [Dict("name" => kind * "_" * direction, "kind" => kind,
            "direction" => direction, "unit" => "", "values" => fill(P_NU, length(ts)),
            "factors" => factors, "slope_factors" => fill(NaN, length(ts)))],
        "_loaded_data" => DataFrame(Time = ts),
        "total_time" => 1.0, "first_time_step" => ts[2], "raw_time_points" => Float64.(ts),
        "load_case" => "normal", "face_normal_axis" => ax,
        "load_component" => ax, "control" => "Strain",
    )
end

function poisson_run_last(exp)
    model_cfg = Dict("Model" => Dict("Geometry" => exp["Geometry"]))
    params = Dict{String,Float64}("E" => P_E, "nu" => P_NU)
    times, inputs, out = run_simulation(params, exp, model_cfg, poisson_builder,
                                        default_build_fe_setup; penalty_mode = true)
    return times, out[first(keys(out))]
end

@testset "Poisson per-step ratio TARGETs" begin
    @testset "header aliases parse to Poisson kind" begin
        m1 = canonical_quantity_name("nu_xy")
        @test m1["kind"] == "Poisson" && m1["direction"] == "XY"
        m2 = canonical_quantity_name("poisson_xz")
        @test m2["kind"] == "Poisson" && m2["direction"] == "XZ"
        m3 = canonical_quantity_name("Poisson YZ")
        @test m3["kind"] == "Poisson" && m3["direction"] == "YZ"
        m4 = canonical_quantity_name("poisson_x")
        @test m4["kind"] == "Poisson" && m4["direction"] == "X"
    end

    @testset "Poisson $dir converges to nu ($solver)" for dir in ("XY", "XZ", "YX", "YZ", "ZX", "ZY"), solver in ("fe", "qp")
        exp = poisson_test_exp(; direction = dir, solver = solver)
        times, sim = poisson_run_last(exp)
        @test all(isfinite, sim[2:end])
        @test sim[end] ≈ P_NU rtol = 1e-3
        err = compute_experiment_error(times, Dict(exp["_target_specs"][1]["name"] => sim), exp)
        @test isfinite(err) && err < 1e-6
    end

    @testset "single-axial Poisson $ax averages transverse strains ($solver)" for ax in ("X", "Y", "Z"), solver in ("fe", "qp")
        exp = poisson_test_exp(; direction = ax, solver = solver)
        times, sim = poisson_run_last(exp)
        @test all(isfinite, sim[2:end])
        @test sim[end] ≈ P_NU rtol = 1e-3
    end

    @testset "workbook round-trip (Hooke oracle)" begin
        # Minimal real xlsx: material + experiment sheets, exercising header-alias parsing, Poisson direction validation, factor-0 masking and INFO lines
        mktempdir() do dir
            path = joinpath(dir, "poisson.xlsx")
            XLSX.openxlsx(path; mode = "w") do xf
                mh = xf[1]
                XLSX.rename!(mh, "Hooke")
                for (c, h) in enumerate(["ID", "Parameters", "Lower bound", "Initial value",
                                         "Upper bound", "Type", "Formula", "Notes"])
                    mh[XLSX.CellRef(1, c)] = h
                end
                mh[XLSX.CellRef(2, 1)] = 1
                mh[XLSX.CellRef(2, 2)] = "E"
                mh[XLSX.CellRef(2, 3)] = 50.0
                mh[XLSX.CellRef(2, 4)] = 100.0
                mh[XLSX.CellRef(2, 5)] = 200.0
                mh[XLSX.CellRef(2, 6)] = "default"
                mh[XLSX.CellRef(3, 1)] = 2
                mh[XLSX.CellRef(3, 2)] = "nu"
                mh[XLSX.CellRef(3, 3)] = 0.1
                mh[XLSX.CellRef(3, 4)] = 0.3
                mh[XLSX.CellRef(3, 5)] = 0.49
                mh[XLSX.CellRef(3, 6)] = "default"

                XLSX.addsheet!(xf, "tension")
                sh = xf["tension"]
                sh[XLSX.CellRef(1, 1)] = "Time"
                sh[XLSX.CellRef(1, 2)] = "Strain_X"
                sh[XLSX.CellRef(1, 3)] = "factor"
                sh[XLSX.CellRef(1, 4)] = "nu_xy"
                sh[XLSX.CellRef(2, 2)] = "INPUT"
                sh[XLSX.CellRef(2, 4)] = "TARGET"
                for (i, t) in enumerate(LinRange(0.0, 1.0, 11))
                    r = 2 + i
                    sh[XLSX.CellRef(r, 1)] = t
                    sh[XLSX.CellRef(r, 2)] = P_STRAIN * t
                    sh[XLSX.CellRef(r, 3)] = i == 1 ? 0.0 : 1.0
                    sh[XLSX.CellRef(r, 4)] = P_NU
                end
            end

            config = load_config(path)
            exp = parse_experiment_sheet(path, "tension", config)
            @test exp["_input_spec"]["kind"] == "Strain"
            @test length(exp["_target_specs"]) == 1
            spec = exp["_target_specs"][1]
            @test spec["kind"] == "Poisson" && spec["direction"] == "XY"
            @test any(w -> occursin("masked", w), exp["_warnings"])

            params = Dict{String,Float64}("E" => P_E, "nu" => P_NU)
            model_cfg = Dict("Model" => Dict("Geometry" => exp["Geometry"]))
            times, _, out = run_simulation(params, exp, model_cfg,
                                           config["_material_builder"],
                                           default_build_fe_setup; penalty_mode = true)
            sim = out[spec["name"]]
            @test sim[end] ≈ P_NU rtol = 1e-3
            err = compute_experiment_error(times, Dict(spec["name"] => sim), exp)
            @test isfinite(err) && err < 1e-6
        end
    end
end
