# Port of tests/chebtech/test_isinf.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref

@testset "chebtech/isinf" begin
    pref = techPref(ChebTech2)
    for testclass in (ChebTech1, ChebTech2)
        # Test a scalar-valued function:
        y = ones(11)
        y[4] = Inf
        f = make(testclass, ValsCoeffs(nothing, y), nothing, nothing)
        @test isinf(f)

        # Test an array-valued function:
        y = ones(11)
        y[4] = Inf
        f = make(testclass, ValsCoeffs(nothing, y), nothing, nothing)
        @test isinf(f)

        # Test a finite scalar-valued function:
        p = pref
        f = make(testclass, x -> x, nothing, p)
        @test !isinf(f)

        # Test a finite array-valued function:
        f = make(testclass, x -> [x, x], nothing, p)
        @test !isinf(f)
    end
end
