# Runs all test_*.jl files in this directory (template for every component).
using Test
@testset "$(basename(@__DIR__))" begin
    for f in sort(filter(x -> startswith(x, "test_") && endswith(x, ".jl"), readdir(@__DIR__)))
        include(joinpath(@__DIR__, f))
    end
end
