# Port of tests/chebtech/test_real.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, vscale, mnorm

@testset "chebtech/real" begin
    pref = techPref(ChebTech2)
    for testclass in (ChebTech1, ChebTech2)
        # Test a scalar-valued function:
        f = make(testclass, x -> exp(im * x) + im * sin(x), nothing, pref)
        g = make(testclass, x -> cos(x), nothing, pref)
        h = real(f)
        @test mnorm(h.coeffs - g.coeffs, Inf) < 10 * vscale(h)[1] * eps()

        # Test an array-valued function:
        f = make(testclass, x -> [exp(im * x) + im * sin(x), -exp(im * x)], nothing, pref)
        g = make(testclass, x -> [cos(x), -real(exp(im * x))], nothing, pref)
        h = real(f)
        @test mnorm(h.coeffs - g.coeffs, Inf) < 10 * maximum(vscale(h) * eps())

        # Test a real function:
        f = make(testclass, x -> im * cos(x), nothing, pref)
        g = real(f)
        @test length(g.coeffs) == 1 && g.coeffs[1] == 0

        # Test an array-valued real function:
        f = make(testclass, x -> im .* [cos(x), sin(x), exp(x)], nothing, pref)
        g = real(f)
        @test size(g.coeffs) == (1, 3) && all(g.coeffs .== 0)
    end
end
