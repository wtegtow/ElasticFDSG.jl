#using TestEnv; TestEnv.activate()
using ElasticFDSG
using Test
using LinearAlgebra
using SpecialFunctions

include(joinpath(@__DIR__, "utils.jl"))

@testset "ElasticFDSG.jl" begin
    include("unit_tests.jl")
    include("analytic_2d.jl")
    include("analytic_3d.jl")
end;