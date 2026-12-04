# Port of tests/trigtech/test_imag.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, vscale, mnorm

@testset "trigtech/imag" begin
    pref = techPref(TrigTech)

    # Test a scalar-valued function.
    f = make(TrigTech, x -> cos(pi * x) + im * sin(pi * x), nothing, pref)
    g = make(TrigTech, x -> sin(pi * x), nothing, pref)
    h = imag(f)
    g = prolong(g, length(h))
    @test norm(h.coeffs - g.coeffs, Inf) < 10 * vscale(h)[1] * eps()

    # Test an array-valued function.
    f = make(TrigTech, x -> [cos(sin(pi * x)) + im * sin(cos(pi * x)), -exp(im * pi * x)], nothing, pref)
    g = make(TrigTech, x -> [sin(cos(pi * x)), -imag(exp(im * pi * x))], nothing, pref)
    h = imag(f)
    g = prolong(g, length(h))
    @test mnorm(h.coeffs - g.coeffs, Inf) < 100 * maximum(vscale(h) .* eps())

    # Test a real function.
    f = make(TrigTech, x -> cos(pi * x), nothing, pref)
    g = imag(f)
    @test length(g.coeffs) == 1

    # Test an array-valued real function.
    f = make(TrigTech, x -> [cos(pi * x), sin(pi * x)], nothing, pref)
    g = imag(f)
    @test size(g.coeffs) == (1, 2) && all(g.coeffs .== 0)
end
