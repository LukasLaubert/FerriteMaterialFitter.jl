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

    for sheet in ("VEVP_Zhao2021_AD", "VEVP_Zhao_AD", "VEVPZhaoAD")
        key = FerriteMaterialFitter.material_registry_key(sheet)
        @test key == "vevpzhao2021ad"
        mat = FerriteMaterialFitter.MATERIAL_MODEL_REGISTRY[key]["builder"](_zhao_params())
        @test mat isa FerriteSolidMechanics.AbstractMaterial
    end

    key = FerriteMaterialFitter.material_registry_key("VEVP_Zhao2021_AT")
    @test key == "vevpzhao2021at"
    @test FerriteMaterialFitter.MATERIAL_MODEL_REGISTRY[key]["builder"](_zhao_params()) isa FerriteSolidMechanics.AbstractMaterial

    key = FerriteMaterialFitter.material_registry_key("VEVP_Mustafa_AD")
    @test key == "vevpmoammm"
    @test FerriteMaterialFitter.MATERIAL_MODEL_REGISTRY[key]["builder"](_moammm_params()) isa FerriteSolidMechanics.AbstractMaterial
end

@testset "Bundled VEPD/Zhao workbooks pass material preflight" begin
    workbook_paths = [
        joinpath(@__DIR__, "..", "projects", "DGEBA+DETDA_VEPDDetrez", "DGEBA_DETDA_VEPDDetrez.xlsx"),
        joinpath(@__DIR__, "..", "projects", "VEVPZhaoTest", "VEVPZhaoTestData.xlsx"),
    ]

    for workbook in workbook_paths
        config = load_config(workbook)
        builder = FerriteMaterialFitter.resolve_material_builder(config, nothing)
        @test isnothing(FerriteMaterialFitter.validate_material_builder!(config, builder))
    end
end

@testset "Interrupt detection sees wrapped interrupts" begin
    @test FerriteMaterialFitter.contains_interrupt_exception(InterruptException())
    @test FerriteMaterialFitter.contains_interrupt_exception(Base.CompositeException([InterruptException()]))
    @test !FerriteMaterialFitter.contains_interrupt_exception(ErrorException("plain failure"))
end
