using Test
using FerriteMaterialFitter
const FMF = FerriteMaterialFitter

@testset "safe formula evaluator" begin
    seval(s, d) = FMF._safe_eval_formula(Meta.parse(s), d)
    d = Dict{String,Float64}("tau1" => 25.0, "G1" => 16.0, "a" => 3.0, "b" => 7.0)
    @test seval("tau1*10", d) ≈ 250.0
    @test seval("tau1/10 + 1", d) ≈ 3.5
    @test seval("sqrt(G1)", d) ≈ 4.0
    @test seval("max(a,b) - min(a,b)", d) ≈ 4.0
    @test seval("-tau1", d) ≈ -25.0
    @test seval("2^3", d) ≈ 8.0
    @test seval("(a + b) * 2", d) ≈ 20.0
    @test seval("pi", d) ≈ Float64(pi)

    # Safety: unknown symbols, indexing, and arbitrary calls must be rejected,
    # not executed.
    @test_throws Exception seval("unknownparam * 2", d)
    @test_throws Exception seval("G1[1]", d)
    @test_throws Exception seval("read(`somefile`)", d)
    @test_throws Exception seval("println(a)", d)
end

@testset "apply_formulas! respects row order and dependencies" begin
    config = Dict{String,Any}(
        "Parameters" => Dict{String,Any}(
            "tau1" => Dict("start" => 25.0, "type" => "default"),
            "tau2" => Dict("start" => 0.0, "type" => "set by"),
            "tau3" => Dict("start" => 0.0, "type" => "set by"),
        ),
        "Formulas" => Dict("tau2" => "tau1*10", "tau3" => "tau2*10"),
        "_parameter_rows" => [
            Dict("name" => "tau1", "type" => "default"),
            Dict("name" => "tau2", "type" => "set by"),
            Dict("name" => "tau3", "type" => "set by"),
        ],
    )
    FMF._compile_formulas!(config)
    p = Dict{String,Float64}("tau1" => 25.0, "tau2" => 0.0, "tau3" => 0.0)
    FMF.apply_formulas!(p, config)
    @test p["tau2"] ≈ 250.0
    @test p["tau3"] ≈ 2500.0   # tau3 depends on the tau2 computed earlier in row order
end
