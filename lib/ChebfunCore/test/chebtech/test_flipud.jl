# Port of tests/chebtech/test_flipud.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, vscale, flipud, mnorm

@testset "chebtech/flipud" begin
    pref = techPref(ChebTech2)
    for testclass in (ChebTech1, ChebTech2)
        # Try some standard calls to flipud
        f = make(testclass, x -> sin(x + 0.5), nothing, pref)
        g = make(testclass, x -> sin(-x + 0.5), nothing, pref)
        h = flipud(f)
        @test mnorm(g.coeffs - h.coeffs, Inf) < 10 * vscale(h)[1] * eps()

        f = make(testclass, x -> [sin(x + 0.5), exp(x)], nothing, pref)
        g = make(testclass, x -> [sin(-x + 0.5), exp(-x)], nothing, pref)
        h = flipud(f)
        @test mnorm(g.coeffs - h.coeffs, Inf) < 10 * maximum(vscale(h) * eps())

        f = make(testclass, x -> sin(im * x + 0.5), nothing, pref)
        g = make(testclass, x -> sin(-im * x + 0.5), nothing, pref)
        h = flipud(f)
        @test mnorm(g.coeffs - h.coeffs, Inf) < 10 * vscale(h)[1] * eps()

        f = make(testclass, x -> [sin(x + 0.5), exp(im * x)], nothing, pref)
        g = make(testclass, x -> [sin(-x + 0.5), exp(-im * x)], nothing, pref)
        h = flipud(f)
        @test mnorm(g.coeffs - h.coeffs, Inf) < 10 * maximum(vscale(h) * eps())
    end
end
