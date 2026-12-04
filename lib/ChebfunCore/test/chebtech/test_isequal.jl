# Port of tests/chebtech/test_isequal.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref

@testset "chebtech/isequal" begin
    pref = techPref(ChebTech2)
    for testclass in (ChebTech1, ChebTech2)
        # Run a few very straightforward tests.
        f = make(testclass, x -> sin(x), nothing, pref)
        g = f
        @test isequal(f, g) && isequal(g, f)

        g = make(testclass, x -> cos(x), nothing, pref)
        @test !isequal(f, g)

        g = make(testclass, x -> [sin(x), cos(x)], nothing, pref)
        @test !isequal(f, g)

        f = g
        @test isequal(f, g)

        g = make(testclass, x -> [sin(x), exp(x)], nothing, pref)
        @test !isequal(f, g)
    end
end
