using Test
using FerriteMaterialFitter
using Printf

@testset "FerriteMaterialFitter" begin
    @printf("\n=== Material registry and preflight ===\n")
    @testset "Material registry" begin
        include("test_material_registry.jl")
    end

    @printf("\n=== Force extraction (Disp vs Force control) ===\n")
    @testset "Force extraction" begin
        include("test_force_extraction.jl")
    end

    @printf("\n=== Comprehensive load cases (30 cases) ===\n")
    @testset "All load cases" begin
        include("test_all_load_cases.jl")
    end

    @printf("\n=== Regression values for simple_shear/Disp ===\n")
    @testset "Regression values" begin
        include("test_regression_values.jl")
    end

    @printf("\n=== 2D code path ===\n")
    @testset "2D code path" begin
        include("test_2d_path.jl")
    end

    @printf("\n=== QP (single material point) solver ===\n")
    @testset "QP solver" begin
        include("test_qp_solver.jl")
    end

    @printf("\n=== Poisson per-step ratio TARGETs ===\n")
    @testset "Poisson TARGETs" begin
        include("test_poisson_targets.jl")
    end

    @printf("\n=== Safe formula evaluator ===\n")
    @testset "Formulas" begin
        include("test_formulas.jl")
    end

    @printf("\n=== Physics, I/O, and parsing ===\n")
    @testset "Physics, I/O, and parsing" begin
        include("test_physics_and_io.jl")
    end
end
