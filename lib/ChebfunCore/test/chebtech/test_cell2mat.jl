# Port of tests/chebtech/test_cell2mat.m
# (As in MATLAB, [g h] calls horzcat and cell2mat of a single object returns
# it; cell2mat of a Vector of chebtechs is checked as well.)
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, vscale, cell2mat

@testset "chebtech/cell2mat" begin
    pref = techPref(ChebTech2)
    for testclass in (ChebTech1, ChebTech2)
        f = make(testclass, x -> [sin(x), cos(x), exp(x)], nothing, pref)
        g = make(testclass, x -> sin(x), nothing, pref)
        h = make(testclass, x -> [cos(x), exp(x)], nothing, pref)

        F = cell2mat([g h])
        @test all(sum(F - f) .< maximum(vscale(f) * eps()))
        F = cell2mat([g, h])
        @test all(sum(F - f) .< maximum(vscale(f) * eps()))
    end
end
