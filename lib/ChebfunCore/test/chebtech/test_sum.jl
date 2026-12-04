# Port of tests/chebtech/test_sum.m
using ChebfunCore, Test, LinearAlgebra, Random
using ChebfunCore: make, techPref, vscale, feval, mnorm

@testset "chebtech/sum" begin
    pref = techPref(ChebTech2)
    for testclass in (ChebTech1, ChebTech2)
        # Spot-check integrals for a couple of functions.
        f = make(testclass, x -> exp(x) - 1, nothing, pref)
        @test abs(sum(f)[1] - 0.350402387287603) < 10 * vscale(f)[1] * eps()

        f = make(testclass, x -> 1 / (1 + x^2), nothing, pref)
        @test abs(sum(f)[1] - pi / 2) < 10 * vscale(f)[1] * eps()

        f = make(testclass, x -> cos(1e4 * x), nothing, pref)
        exact = -6.112287777765043e-05
        @test abs(sum(f)[1] - exact) / abs(exact) < 1e6 * vscale(f)[1] * eps()

        z = exp(2 * pi * im / 6)
        f = make(testclass, t -> sinh(t * z), nothing, pref)
        @test abs(sum(f)[1]) < 10 * vscale(f)[1] * eps()

        # Check a few basic properties.
        a = 2
        b = -1im
        f = make(testclass, x -> x * sin(x^2) - 1, nothing, pref)
        df = diff(f)
        g = make(testclass, x -> exp(-x^2), nothing, pref)
        dg = diff(g)
        fg = f .* g
        gdf = g .* df
        fdg = f .* dg

        tol_f = 10 * vscale(f)[1] * eps()
        tol_g = 10 * vscale(f)[1] * eps()
        tol_df = 10 * vscale(df)[1] * eps()
        tol_dg = 10 * vscale(dg)[1] * eps()
        tol_fg = 10 * vscale(fg)[1] * eps()
        tol_fdg = 10 * vscale(fdg)[1] * eps()
        tol_gdf = 10 * vscale(gdf)[1] * eps()

        # Linearity.
        @test abs(sum(a * f + b * g)[1] - (a * sum(f)[1] + b * sum(g)[1])) < max(tol_f, tol_g)

        # Integration-by-parts.
        @test abs(sum(fdg)[1] - (feval(fg, 1) - feval(fg, -1) - sum(gdf)[1])) <
              maximum([tol_fdg; tol_gdf; tol_fg])

        # Fundamental Theorem of Calculus.
        @test abs(sum(df)[1] - (feval(f, 1) - feval(f, -1))) < max(tol_df, tol_f)
        @test abs(sum(dg)[1] - (feval(g, 1) - feval(g, -1))) < max(tol_dg, tol_g)

        # Check operation for array-valued chebtech objects.
        f = make(testclass, x -> [sin(x), x^2, exp(im * x)], nothing, pref)
        I = sum(f)
        I_exact = [0 2 / 3 2 * sin(1)]
        @test maximum(abs.(I - I_exact)) < 10 * maximum(vscale(f) * eps())

        # Generate a few random points to use as test values.
        Random.seed!(6178)
        x = 2 .* rand(100) .- 1

        # DIM option with array-valued input.
        g = sum(f, 2)
        h = x -> sin.(x) .+ x .^ 2 .+ exp.(im .* x)
        @test mnorm(feval(g, x) - h(x), Inf) < 10 * maximum(vscale(g) * eps())

        # DIM option with non-array-valued input should leave everything alone.
        h = make(testclass, x -> cos(x))
        sumh2 = sum(h, 2)
        @test all(h.coeffs .== sumh2.coeffs)
    end
end
