# Port of tests/chebtech/test_alias.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, vscale, alias, chebpts, coeffs2vals, mnorm

@testset "chebtech/alias" begin
    pref = techPref(ChebTech2)
    for testclass in (ChebTech1, ChebTech2)
        F = sin
        f = make(testclass, x -> F(x), nothing, pref)

        k = 11
        g = copy(f)
        g.coeffs = alias(testclass, f.coeffs, k)
        x = chebpts(testclass, k)
        values = coeffs2vals(testclass, g.coeffs)
        @test mnorm(values - F.(x), Inf) < 10 * vscale(g)[1] * eps()

        g.coeffs = alias(testclass, f.coeffs, 2)
        exact_values = sin.(chebpts(testclass, 2))
        values = coeffs2vals(testclass, g.coeffs)
        @test size(g, 1) == 2 && mnorm(values - exact_values, Inf) < 1e1 * vscale(g)[1] * eps()

        F = sin
        f = make(testclass, x -> [F(x), -F(x)], nothing, pref)
        k = 11
        g = copy(f)
        g.coeffs = alias(testclass, f.coeffs, k)
        x = chebpts(testclass, k)
        values = coeffs2vals(testclass, g.coeffs)
        @test mnorm(values - [F.(x) -F.(x)], Inf) < 10 * maximum(vscale(g) * eps())

        g = copy(f)
        g.coeffs = alias(testclass, f.coeffs, 2)
        y = chebpts(testclass, 2)
        exact_values = [sin.(y) -sin.(y)]
        values = coeffs2vals(testclass, g.coeffs)
        @test size(g, 1) == 2 && mnorm(values - exact_values, Inf) < 10 * maximum(vscale(g) * eps())

        F = x -> sin(1000 * x)
        f = make(testclass, x -> [F(x), -F(x)], nothing, pref)
        k = 32
        g = copy(f)
        g.coeffs = alias(testclass, f.coeffs, k)
        x = chebpts(testclass, k)
        values = coeffs2vals(testclass, g.coeffs)
        @test mnorm(values - [F.(x) -F.(x)], Inf) < 1e3 * maximum(vscale(g) * eps())

        k = 100
        g = copy(f)
        g.coeffs = alias(testclass, f.coeffs, k)
        x = chebpts(testclass, k)
        values = coeffs2vals(testclass, g.coeffs)
        @test mnorm(values - [F.(x) -F.(x)], Inf) < 1e4 * maximum(vscale(g) * eps())

        g = copy(f)
        g.coeffs = alias(testclass, f.coeffs, 2)
        y = chebpts(testclass, 2)
        exact_values = [sin.(1000 * y) -sin.(1000 * y)]
        values = coeffs2vals(testclass, g.coeffs)
        @test size(g, 1) == 2 && mnorm(values - exact_values, Inf) < 1e3 * eps()

        F = x -> cos(1000 * x)
        f = make(testclass, x -> [F(x), -F(x)], nothing, pref)

        g = copy(f)
        g.coeffs = alias(testclass, f.coeffs, 1)
        values = coeffs2vals(testclass, g.coeffs)
        @test size(g, 1) == 1 && mnorm(values - [1 -1], Inf) < 1e2 * maximum(vscale(g) * eps())

        g = copy(f)
        g.coeffs = alias(testclass, f.coeffs, 2)
        y = chebpts(testclass, 2)
        exact_values = [cos.(1000 * y) -cos.(1000 * y)]
        values = coeffs2vals(testclass, g.coeffs)
        @test length(g) == 2 && mnorm(values - exact_values, Inf) < 1e3 * maximum(vscale(g) * eps())
    end
end
