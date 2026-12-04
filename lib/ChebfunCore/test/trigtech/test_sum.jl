# Port of tests/trigtech/test_sum.m
using ChebfunCore, Test, LinearAlgebra, Random
using ChebfunCore: make, techPref, vscale

@testset "trigtech/sum" begin
    pref = techPref(TrigTech)

    # Spot-check integrals for a couple of functions.
    f = make(TrigTech, x -> exp(sin(pi * x)) - 1, nothing, pref)
    @test abs(sum(f)[1] - 0.532131755504017) < 10 * vscale(f)[1] * eps()

    f = make(TrigTech, x -> 3 / (4 - cos(pi * x)), nothing, pref)
    @test abs(sum(f)[1] - 1.549193338482967) < 10 * vscale(f)[1] * eps()

    f = make(TrigTech, x -> 1 + cos(1e4 * pi * x), nothing, pref)
    exact = 2
    @test abs(sum(f)[1] - exact) / exact < 100 * vscale(f)[1] * eps()

    f = make(TrigTech, x -> 1 + im * cos(40 * pi * x), nothing, pref)
    exact = 2
    @test abs(sum(f)[1] - exact) / exact < 10 * vscale(f)[1] * eps()

    # Check a few basic properties.
    a = 2
    b = -im
    f = make(TrigTech, x -> exp(cos(pi * x)) - 1, nothing, pref)
    df = diff(f)
    g = make(TrigTech, x -> cos(4 * sin(10 * pi * x)), nothing, pref)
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
    @test abs(sum(fdg)[1] - (feval(fg, 1) - feval(fg, -1) - sum(gdf)[1])) < maximum([tol_fdg; tol_gdf; tol_fg])

    # Fundamental Theorem of Calculus.
    @test abs(sum(df)[1] - (feval(f, 1) - feval(f, -1))) < max(tol_df, tol_f)
    @test abs(sum(dg)[1] - (feval(g, 1) - feval(g, -1))) < max(tol_dg, tol_g)

    # Check operation for array-valued TRIGTECH objects.
    f = make(TrigTech, x -> [sin(pi * x), 1 - cos(1e2 * pi * x), sin(cos(pi * x))], nothing, pref)
    I = sum(f)
    I_exact = [0 2 0]
    @test maximum(abs.(I - I_exact)) < 10 * maximum(vscale(f) .* eps())

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    # DIM option with array-valued input.
    g = sum(f, 2)
    h = x -> sin(pi * x) + 1 - cos(1e2 * pi * x) + sin(cos(pi * x))
    @test norm(feval(g, x) - h.(x), Inf) < 1e3 * maximum(vscale(g) .* eps())

    # DIM option with non-array-valued input should leave everything alone.
    h = make(TrigTech, x -> cos(pi * x))
    sumh2 = sum(h, 2)
    @test all(h.coeffs .== sumh2.coeffs)
end
