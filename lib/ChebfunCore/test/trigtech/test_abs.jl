# Port of tests/trigtech/test_abs.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, normest

@testset "trigtech/abs" begin
    pref = techPref(TrigTech)

    # Test a positive function:
    F = x -> sin(pi * x) + 2
    f = make(TrigTech, x -> F(x), nothing, pref)
    h = abs(f)
    @test normest(h - f) < 10 * eps()

    # Test a negative function:
    f2 = make(TrigTech, x -> -F(x), nothing, pref)
    h = abs(f2)
    @test normest(h + f2) < 10 * eps()

    # Test a complex-valued function:
    F = x -> exp(im * pi * x)
    f = make(TrigTech, x -> F(x), nothing, pref)
    h = abs(f)
    @test normest(h - 1) < 10 * eps()

    # Test a complex array-valued function:
    F = x -> [(2 + sin(pi * x)) * exp(im * pi * x), -(2 + sin(pi * x)) * exp(im * pi * x), 2 + sin(pi * x)]
    f = make(TrigTech, x -> F(x), nothing, pref)
    g = make(TrigTech, x -> [2 + sin(pi * x), 2 + sin(pi * x), 2 + sin(pi * x)])
    h = abs(f)
    @test normest(h - g) < 10 * eps()
end
