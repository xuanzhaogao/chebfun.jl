# Port of tests/chebtech/test_isreal.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref

@testset "chebtech/isreal" begin
    pref = techPref(ChebTech2)
    for testclass in (ChebTech1, ChebTech2)
        # Test a scalar-valued function:
        f = make(testclass, x -> sin(x) + im * cos(x), nothing, pref)
        @test !isreal(f)

        f = make(testclass, x -> im * cos(x), nothing, pref)
        @test !isreal(f)

        f = make(testclass, x -> sin(x), nothing, pref)
        @test isreal(f)

        # Test an array-valued function:
        f = make(testclass, x -> [sin(x) + im * cos(x), exp(x)], nothing, pref)
        @test !isreal(f)

        f = make(testclass, x -> [im * cos(x), exp(x)], nothing, pref)
        @test !isreal(f)

        f = make(testclass, x -> [sin(x), exp(x)], nothing, pref)
        @test isreal(f)
    end
end
