# Port of tests/trigtech/test_sign.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, normest, _trigtech_mlinspace

@testset "trigtech/sign" begin
    pref = techPref(TrigTech)

    # Test a positive function:
    F = x -> sin(pi * x) + 2
    f = make(TrigTech, x -> F(x), nothing, pref)
    h = sign(f)
    @test normest(h - 1) < 10 * eps()

    # Test a negative function:
    f2 = make(TrigTech, x -> -F(x), nothing, pref)
    h = sign(f2)
    @test normest(h + 1) < 10 * eps()

    # Test a complex-valued function:
    F = x -> exp(im * pi * x)
    f = make(TrigTech, x -> F(x), nothing, pref)
    h = sign(f)
    @test normest(h - f) < 10 * eps()

    # Test a complex array-valued function:
    xx = reshape(_trigtech_mlinspace(-0.95, 0.97, 100), 1, :)
    F = x -> [(2 + sin(pi * x)) * exp(im * pi * x), -(2 + sin(pi * x)) * exp(im * pi * x), 2 + sin(pi * x)]
    f = make(TrigTech, x -> F(x), nothing, pref)
    ff = feval(f, xx)
    gg = ff ./ abs.(ff)
    h = sign(f)
    hh = feval(h, xx)
    @test norm(hh - gg, Inf) < 10 * eps()
end
