# Port of tests/trigtech/test_real.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, vscale, mnorm

@testset "trigtech/real" begin
    pref = techPref(TrigTech)

    # Test a scalar-valued function.
    f = make(TrigTech, x -> exp(20im * pi * x) + im * sin(100 * pi * x), nothing, pref)
    g = make(TrigTech, x -> cos(20 * pi * x), nothing, pref)
    h = real(f)
    g = prolong(g, length(h))
    @test norm(h.coeffs - g.coeffs, Inf) < 10 * vscale(h)[1] * eps()

    # Test an array-valued function.
    f = make(TrigTech, x -> [exp(20im * pi * x) + im * sin(100 * pi * x), -exp(10im * pi * x)], nothing, pref)
    g = make(TrigTech, x -> [cos(20 * pi * x), -real(exp(10im * pi * x))], nothing, pref)
    h = real(f)
    n = max(length(g), length(h))
    g = prolong(g, n); h = prolong(h, n)
    @test mnorm(h.coeffs - g.coeffs, Inf) < 10 * maximum(vscale(h) .* eps())

    # Test a real function.
    f = im * make(TrigTech, x -> cos(30 * pi * x), nothing, pref)
    g = real(f)
    @test length(g.coeffs) == 1 && g.coeffs[1] == 0

    # Test an array-valued real function.
    f = im * make(TrigTech, x -> [cos(99 * pi * x), sin(99 * pi * x), exp(cos(pi * x))], nothing, pref)
    g = real(f)
    @test size(g.coeffs) == (1, 3) && all(g.coeffs .== 0)
end
