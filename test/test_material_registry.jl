using FerriteSolidMechanics

function _registry_builder(sheet::String)
    key = FerriteMaterialFitter.material_registry_key(sheet)
    @test key !== nothing
    return FerriteMaterialFitter.MATERIAL_MODEL_REGISTRY[key]["builder"]
end

function _build_from_sheet(sheet::String, pairs::Pair{String,Float64}...)
    params = Dict{String,Float64}(pairs)
    mat = _registry_builder(sheet)(params)
    @test mat isa FerriteSolidMechanics.AbstractMaterial
    return mat
end

function _zhao_params()
    return Dict{String,Float64}(
        "muE" => 100.0,
        "kappa" => 1000.0,
        "NV" => 6.0,
        "beta" => 0.0,
        "alpha" => 0.0,
        "muVe" => 50.0,
        "muVN" => 10.0,
        "tauHat1" => 0.1,
        "tauHatN" => 10.0,
        "m1" => 1.0,
        "mN" => 1.0,
        "taucut1" => 0.01,
        "taucutN" => 0.1,
        "muV" => 5.0,
        "dt_scale" => 1.0,
    )
end

function _moammm_params()
    params = Dict{String,Float64}(
        "order" => 1.0,
        "KK_inf" => 1000.0,
        "GG_inf" => 100.0,
        "alpha" => 1.0,
        "nu_p" => 0.3,
        "eta" => 1.0,
        "p_exp" => 1.0,
        "sigmac0" => 10.0,
        "hc1" => 1.0,
        "hc2" => 1.0,
        "hcexp" => 1.0,
        "sigmat0" => 10.0,
        "ht1" => 1.0,
        "ht2" => 1.0,
        "htexp" => 1.0,
        "hb0" => 1.0,
        "hb1" => 1.0,
        "hb2" => 1.0,
    )
    for i in 1:8
        params["KK$(i)"] = 10.0 / i
        params["k$(i)"] = 0.1 * i
        params["GG$(i)"] = 5.0 / i
        params["g$(i)"] = 0.2 * i
    end
    return params
end

@testset "Material registry uses current FerriteSolidMechanics constructors" begin
    _build_from_sheet("Hooke", "E" => 100.0, "nu" => 0.3)
    _build_from_sheet("Hooke", "E" => 100.0, "nu" => 0.3, "is_2d" => 1.0, "is_plane_stress" => 1.0)
    _build_from_sheet("NeoHooke", "E" => 100.0, "nu" => 0.3)
    _build_from_sheet("ArrudaBoyce", "mu" => 10.0, "kappa" => 1000.0, "N" => 5.0)
    _build_from_sheet("MooneyRivlin", "C10" => 10.0, "C01" => 2.0, "kappa" => 1000.0)
    _build_from_sheet("Ogden", "mu" => 10.0, "alpha" => 1.3, "kappa" => 1000.0)
    _build_from_sheet("J2Plasticity", "E" => 100.0, "nu" => 0.3, "sigma0" => 1.0, "H" => 10.0)
    _build_from_sheet("VEPD_Detrez2010", "E" => 100.0, "nu" => 0.3, "R0" => 1.0, "Q" => 1.0, "b" => 1.0, "alpha" => 1.0, "beta" => 1.0, "N_ab" => 1.0, "mu_ab" => 1.0, "G1" => 1.0, "tau1" => 1.0)

    key = FerriteMaterialFitter.material_registry_key("VEVP_Zhao2021_AD")
    @test key == "vevpzhao2021ad"
    @test FerriteMaterialFitter.MATERIAL_MODEL_REGISTRY[key]["builder"](_zhao_params()) isa FerriteSolidMechanics.AbstractMaterial

    key = FerriteMaterialFitter.material_registry_key("VEVP_Zhao2021_AT")
    @test key == "vevpzhao2021at"
    @test FerriteMaterialFitter.MATERIAL_MODEL_REGISTRY[key]["builder"](_zhao_params()) isa FerriteSolidMechanics.AbstractMaterial

    key = FerriteMaterialFitter.material_registry_key("VEVP_MOAMMM")
    @test key == "vevpmoammm"
    @test FerriteMaterialFitter.MATERIAL_MODEL_REGISTRY[key]["builder"](_moammm_params()) isa FerriteSolidMechanics.AbstractMaterial

    for legacy_alias in (
        "VEPD_Detrez_AD", "VEPDDetrez",
        "VEVP_Zhao_AD", "VEVPZhaoAD",
        "VEVP_Zhao_AT", "VEVPZhaoAT",
        "VEVP_Mustafa_AD", "VEVPMustafaAD",
        "Arruda_Boyce", "Mooney_Rivlin", "J2_Plasticity",
    )
        @test isnothing(FerriteMaterialFitter.material_registry_key(legacy_alias))
    end
end

@testset "Sample PolystyreneMD_VEVPZhao2021_example workbook passes material preflight" begin
    workbook = joinpath(@__DIR__, "..", "projects", "PolystyreneMD_VEVPZhao2021_example", "params+data_PS_VEVPZhao2021.xlsx")
    config = load_config(workbook)
    builder = FerriteMaterialFitter.resolve_material_builder(config, nothing)
    @test isnothing(FerriteMaterialFitter.validate_material_builder!(config, builder))
end

@testset "Interrupt detection sees wrapped interrupts" begin
    @test FerriteMaterialFitter.contains_interrupt_exception(InterruptException())
    @test FerriteMaterialFitter.contains_interrupt_exception(Base.CompositeException([InterruptException()]))
    @test !FerriteMaterialFitter.contains_interrupt_exception(ErrorException("plain failure"))
end

@testset "Custom unregistered material model sheet works with custom builder" begin
    XLSX = FerriteMaterialFitter.XLSX
    mktempdir() do tmp
        wb = joinpath(tmp, "custom_mat.xlsx")
        XLSX.openxlsx(wb; mode="w") do xf
            cfg = xf[1]
            XLSX.rename!(cfg, "config")
            cfg[1, 1:2] = ["Setting", "Value"]
            cfg[2, 1:2] = ["num_simsteps", 4]
            cfg[3, 1:2] = ["save_plots", false]
            cfg[4, 1:2] = ["save_input_plots", false]
            cfg[5, 1:2] = ["save_csv", false]
            cfg[6, 1:2] = ["save_vtk", false]

            mat = XLSX.addsheet!(xf, "MyCustomHooke")
            mat[1, 1:6] = ["ID", "Parameters", "Lower bound", "Initial value", "Upper bound", "Type"]
            mat[2, 1:6] = [1, "k1", 50.0, 100.0, 200.0, "default"]
            mat[3, 1:6] = [2, "k2", 0.1, 0.3, 0.45, "fixed"]

            exp = XLSX.addsheet!(xf, "ten")
            exp[1, 1:3] = ["Time", "Strain_X", "Stress_X"]
            exp[2, 1:3] = ["", "INPUT", "TARGET"]
            for (i, t) in enumerate(range(0.0, 1.0; length=5))
                exp[2 + i, 1:3] = [t, 0.01 * t, 100.0 * 0.01 * t]
            end
        end

        @test_throws ErrorException load_config(wb)
        cfg = load_config(wb; allow_custom_material=true)
        @test cfg["_material_model_name"] == "MyCustomHooke"
        @test isnothing(cfg["_material_registry_key"])

        my_builder(p::Dict) = Hooke(p["k1"], p["k2"])
        out_dir = run_optimization(wb, my_builder; mode="test")
        @test isdir(out_dir)
    end
end

@testset "Arbitrary indexed parameter counts (no hard cap)" begin
    # Ogden with 12 terms (> old cap of 8)
    og_params = Dict{String,Float64}("kappa" => 1000.0)
    for i in 1:12
        og_params["mu$(i)"] = 1.0 / i
        og_params["alpha$(i)"] = 1.0 + 0.1 * i
    end
    mat_og = _registry_builder("Ogden")(og_params)
    @test mat_og isa FerriteSolidMechanics.AbstractMaterial
    @test length(mat_og.μ) == 12
    og_entry = FerriteMaterialFitter.MATERIAL_MODEL_REGISTRY["ogden"]
    @test FerriteMaterialFitter._is_known_material_param("mu12", og_entry)
    @test FerriteMaterialFitter._is_known_material_param("alpha99", og_entry)
    @test !FerriteMaterialFitter._is_known_material_param("mu0", og_entry)
    @test !FerriteMaterialFitter._is_known_material_param("mu_extra", og_entry)

    # VEPD_Detrez2010 with 25 branches (> old cap of 20)
    det_params = Dict{String,Float64}(
        "E" => 100.0, "nu" => 0.3, "R0" => 1.0, "Q" => 1.0, "b" => 1.0,
        "alpha" => 1.0, "beta" => 1.0, "N_ab" => 1.0, "mu_ab" => 1.0,
    )
    for i in 1:25
        det_params["G$(i)"] = 1.0 / i
        det_params["tau$(i)"] = 0.1 * i
    end
    mat_det = _registry_builder("VEPD_Detrez2010")(det_params)
    @test mat_det isa FerriteSolidMechanics.AbstractMaterial
    det_bad = copy(det_params)
    det_bad["G26"] = 0.5
    @test_throws ErrorException _registry_builder("VEPD_Detrez2010")(det_bad)

    # VEVP_MOAMMM with 25 branches (> old cap of 20)
    mo_params = _moammm_params()
    for i in 9:25
        mo_params["KK$(i)"] = 10.0 / i
        mo_params["k$(i)"] = 0.1 * i
        mo_params["GG$(i)"] = 5.0 / i
        mo_params["g$(i)"] = 0.2 * i
    end
    mat_mo = _registry_builder("VEVP_MOAMMM")(mo_params)
    @test mat_mo isa FerriteSolidMechanics.AbstractMaterial
    mo_bad = copy(mo_params)
    mo_bad["KK26"] = 1.0
    @test_throws ErrorException _registry_builder("VEVP_MOAMMM")(mo_bad)

    # Workbook with Detrez branch 25 must not flag G25/tau25 as unnecessary
    XLSX = FerriteMaterialFitter.XLSX
    mktempdir() do tmp
        wb = joinpath(tmp, "detrez25.xlsx")
        XLSX.openxlsx(wb; mode="w") do xf
            cfg = xf[1]; XLSX.rename!(cfg, "config")
            cfg[1, 1:2] = ["Setting", "Value"]
            mat = XLSX.addsheet!(xf, "VEPD_Detrez2010")
            mat[1, 1:6] = ["ID", "Parameters", "Lower bound", "Initial value", "Upper bound", "Type"]
            rows = [
                ("E", 100.0), ("nu", 0.3), ("R0", 1.0), ("Q", 1.0), ("b", 1.0),
                ("alpha", 1.0), ("beta", 1.0), ("N_ab", 1.0), ("mu_ab", 1.0),
                ("G1", 1.0), ("tau1", 0.1), ("G25", 0.05), ("tau25", 2.5),
            ]
            for (idx, (nm, val)) in enumerate(rows)
                mat[idx + 1, 1:6] = [idx, nm, 0.0, val, 1000.0, "fixed"]
            end
        end
        cfg = load_config(wb)
        @test isempty(cfg["_unnecessary_parameter_names"])
    end
end
