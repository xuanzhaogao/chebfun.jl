# Port of tests/chebtech/test_conj.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, vscale, mnorm

@testset "chebtech/conj" begin
    pref = techPref(ChebTech2)
    for testclass in (ChebTech1, ChebTech2)
        # Test a scalar-valued function:
        f = make(testclass, x -> cos(x) + im * sin(x), nothing, pref)
        g = make(testclass, x -> cos(x) - im * sin(x), nothing, pref)
        h = conj(f)
        @test mnorm(h.coeffs - g.coeffs, Inf) < 10 * vscale(h)[1] * eps()

        # Test an array-valued function:
        f = make(testclass, x -> [cos(x) + im * sin(x), -exp(im * x)], nothing, pref)
        g = make(testclass, x -> cos(x) - im * sin(x), nothing, pref)
        h = conj(f)
        @test mnorm(h.coeffs - [g.coeffs -(g.coeffs)], Inf) < 10 * maximum(vscale(h) * eps())
    end
end
