# Port of tests/chebtech/test_fliplr.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, fliplr

@testset "chebtech/fliplr" begin
    pref = techPref(ChebTech2)
    for testclass in (ChebTech1, ChebTech2)
        # Conduct a few very straightforward tests.

        f = make(testclass, x -> sin(x), nothing, pref)
        @test isequal(f, fliplr(f))

        f = make(testclass, x -> [sin(x), cos(x)], nothing, pref)
        g = make(testclass, x -> [cos(x), sin(x)], nothing, pref)
        @test isequal(fliplr(f), g)
    end
end
