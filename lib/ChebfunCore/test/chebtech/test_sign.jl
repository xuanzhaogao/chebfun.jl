# Port of tests/chebtech/test_sign.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, feval, normest, linspace, mnorm

@testset "chebtech/sign" begin
    pref = techPref(ChebTech2)
    for testclass in (ChebTech1, ChebTech2)
        # Test a positive function:
        F = x -> sin(x) + 2
        f = make(testclass, x -> F(x), nothing, pref)
        h = sign(f)
        @test normest(h - 1) < 10 * eps()

        # Test a negative function:
        f2 = make(testclass, x -> -F(x), nothing, pref)
        h = sign(f2)
        @test normest(h + 1) < 10 * eps()

        # Test a complex-valued function:
        F = x -> exp(im * pi * x)
        f = make(testclass, x -> F(x), nothing, pref)
        h = sign(f)
        @test normest(h - f) < 1e2 * eps()

        # Test a complex array-valued function:
        xx = reshape(linspace(-0.95, 0.97, 100), 1, :)   # MATLAB row vector
        F = x -> [(2 + sin(x)) * exp(im * pi * x), -(2 + sin(x)) * exp(im * pi * x), 2 + sin(x)]
        f = make(testclass, x -> F(x), nothing, pref)
        ff = feval(f, xx)
        gg = ff ./ abs.(ff)
        h = sign(f)
        hh = feval(h, xx)
        @test mnorm(hh - gg, Inf) < 10 * eps()
    end
end
