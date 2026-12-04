# Port of tests/chebtech/test_prolong.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, vscale, prolong, chebpts, coeffs2vals, mnorm

@testset "chebtech/prolong" begin
    pref = techPref(ChebTech2)
    for testclass in (ChebTech1, ChebTech2)
        F = sin
        f = make(testclass, x -> F(x), nothing, pref)
        g = prolong(f, 1)
        @test size(g, 1) == 1 && mnorm(g.coeffs, Inf) < 10 * eps()

        F = sin
        f = make(testclass, x -> [F(x), -F(x)], nothing, pref)
        g = prolong(f, 1)
        @test size(g, 1) == 1 && mnorm(g.coeffs, Inf) < 10 * eps()

        g = prolong(f, length(f))
        fvalues = coeffs2vals(testclass, f.coeffs)
        gvalues = coeffs2vals(testclass, g.coeffs)
        @test all(vec(fvalues) .== vec(gvalues))

        k = 32
        g = prolong(f, k)
        x = chebpts(testclass, k)
        values = coeffs2vals(testclass, g.coeffs)
        @test mnorm(values - [F.(x) -F.(x)], Inf) < 10 * maximum(vscale(g) * eps())

        k = 100
        g = prolong(f, k)
        x = chebpts(testclass, k)
        values = coeffs2vals(testclass, g.coeffs)
        @test mnorm(values - [F.(x) -F.(x)], Inf) < 10 * maximum(vscale(g) * eps())

        F = x -> sin(1000 * x)
        f = make(testclass, x -> [F(x), -F(x)], nothing, pref)
        g = prolong(f, 1)
        @test size(g, 1) == 1 && mnorm(g.coeffs, Inf) < 1e2 * eps()

        v = [1 2 3]
        f = make(testclass, v, nothing, pref)
        g = prolong(f, 5)
        values = coeffs2vals(testclass, g.coeffs)
        @test mnorm(values - repeat([1 2 3], 5, 1), Inf) < 10 * maximum(vscale(g) * eps())
    end
end
