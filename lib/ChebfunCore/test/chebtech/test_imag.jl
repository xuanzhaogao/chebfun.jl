# Port of tests/chebtech/test_imag.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, vscale, prolong, mnorm

@testset "chebtech/imag" begin
    pref = techPref(ChebTech2)
    for testclass in (ChebTech1, ChebTech2)
        # Test a scalar-valued function:
        f = make(testclass, x -> exp(x) + im * sin(x), nothing, pref)
        g = make(testclass, x -> sin(x), nothing, pref)
        h = imag(f)
        h = prolong(h, length(g))
        @test mnorm(h.coeffs - g.coeffs, Inf) < 10 * vscale(h)[1] * eps()

        # Test an array-valued function:
        f = make(testclass, x -> [exp(x) + im * sin(x), -exp(im * x)], nothing, pref)
        g = make(testclass, x -> [sin(x), -imag(exp(im * x))], nothing, pref)
        h = imag(f)
        h = prolong(h, length(g))
        @test mnorm(h.coeffs - g.coeffs, Inf) < 10 * maximum(vscale(h) * eps())

        # Test a real function:
        f = make(testclass, x -> cos(x), nothing, pref)
        g = imag(f)
        @test length(g.coeffs) == 1

        # Test an array-valued real function:
        f = make(testclass, x -> [cos(x), sin(x), exp(x)], nothing, pref)
        g = imag(f)
        @test size(g.coeffs) == (1, 3) && all(g.coeffs .== 0)
    end
end
