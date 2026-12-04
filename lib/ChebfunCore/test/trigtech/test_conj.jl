# Port of tests/trigtech/test_conj.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, vscale, mnorm

@testset "trigtech/conj" begin
    pref = techPref(TrigTech)

    # Test a scalar-valued function:
    f = make(TrigTech, x -> cos(pi * x) + im * sin(pi * x), nothing, pref)
    g = make(TrigTech, x -> cos(pi * x) - im * sin(pi * x), nothing, pref)
    h = conj(f)
    @test norm(h.coeffs - g.coeffs, Inf) < 10 * vscale(h)[1] * eps()

    # Test an array-valued function:
    f = make(TrigTech, x -> [cos(pi * x) + im * sin(pi * x), -exp(im * pi * x)], nothing, pref)
    g = make(TrigTech, x -> cos(pi * x) - im * sin(pi * x), nothing, pref)
    h = conj(f)
    @test mnorm(h.coeffs - [g.coeffs -(g.coeffs)], Inf) < 10 * maximum(vscale(h) .* eps())

    # Test an array-valued function with a real column and complex column
    f = make(TrigTech, x -> [exp(cos(pi * x)), exp(im * pi * x)], nothing, pref)
    g = make(TrigTech, x -> [exp(cos(pi * x)), cos(pi * x) - im * sin(pi * x)], nothing, pref)
    h = conj(f)
    @test mnorm(h.coeffs - g.coeffs, Inf) < 10 * maximum(vscale(h) .* eps())
end
