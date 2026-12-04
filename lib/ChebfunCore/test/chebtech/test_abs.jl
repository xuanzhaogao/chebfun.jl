# Port of tests/chebtech/test_abs.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, normest

@testset "chebtech/abs" begin
    pref = techPref(ChebTech2)
    for testclass in (ChebTech1, ChebTech2)
        # Test a positive function:
        F = x -> sin(x) + 2
        f = make(testclass, x -> F(x), nothing, pref)
        h = abs(f)
        @test normest(h - f) < 10 * eps()

        # Test a negative function:
        f2 = make(testclass, x -> -F(x), nothing, pref)
        h = abs(f2)
        @test normest(h + f2) < 10 * eps()

        # Test a complex-valued function:
        F = x -> exp(im * pi * x)
        f = make(testclass, x -> F(x), nothing, pref)
        h = abs(f)
        @test normest(h - 1) < 1e2 * eps()

        # Test a complex array-valued function:
        F = x -> [(2 + sin(x)) * exp(im * pi * x), -(2 + sin(x)) * exp(im * pi * x), 2 + sin(x)]
        f = make(testclass, x -> F(x), nothing, pref)
        g = make(testclass, x -> [2 + sin(x), 2 + sin(x), 2 + sin(x)])
        h = abs(f)
        @test normest(h - g) < 1e1 * eps()
    end
end
