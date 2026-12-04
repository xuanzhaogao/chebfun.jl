# Port of tests/bndfun/test_sum.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct, feval, mpower
using Base: get

@testset "bndfun/sum" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))
    s = x -> x isa AbstractArray ? x[1] : x      # 1x1 result -> scalar

    # Set a domain
    dom = [-2.0, 7.0]

    # Create seed for random number generator
    Random.seed!(6178)

    # Generate a few random points to use as test values.
    x = (dom[2] - dom[1]) .* rand(1000) .+ dom[1]

    # Spot-check integrals for a couple of functions.
    f = bndfun(x -> exp(x) - 1, MStruct(domain = dom), pref)
    @test abs(s(sum(f)) - 1.087497823145222e3) < 10 * vsm(f) * eps()

    f = bndfun(x -> 1 / (1 + x^2), MStruct(domain = dom), pref)
    @test abs(s(sum(f)) - (atan(-dom[1]) + atan(dom[2]))) < 10 * vsm(f) * eps()

    f = bndfun(x -> cos(1e4 * x), MStruct(domain = dom), pref)
    exact = (sin(1e4 * dom[2]) - sin(1e4 * dom[1])) / 1e4
    @test abs(s(sum(f)) - exact) < 100 * vsm(f) * eps()

    z = exp(2 * pi * im / 6)
    f = bndfun(t -> sinh(t * z), MStruct(domain = dom), pref)
    exact = ((cos(sqrt(3) - 1im) - cos((7 * sqrt(3)) / 2 - 7im / 2)) * (sqrt(3) + 1im) * 1im) / 2
    @test abs(s(sum(f)) - exact) < 10 * vsm(f) * eps()

    # Check a few basic properties.
    a = 2
    b = -1im
    f = bndfun(x -> x * sin(x^2) - 1, MStruct(domain = dom), pref)
    df = diff(f)
    g = bndfun(x -> exp(-(x / 10)^2), MStruct(domain = dom), pref)
    dg = diff(g)
    fg = f .* g
    gdf = g .* df
    fdg = f .* dg

    tol_f = 10 * vsm(f) * eps()
    tol_g = 10 * vsm(g) * eps()
    tol_fg = 10 * vsm(fg) * eps()
    tol_df = 10 * vsm(df) * eps()
    tol_dg = 10 * vsm(dg) * eps()
    tol_gdf = 10 * vsm(gdf) * eps()
    tol_fdg = 10 * vsm(fdg) * eps()

    # Linearity.
    @test abs(s(sum(a * f + b * g)) - (a * s(sum(f)) + b * s(sum(g)))) < max(tol_f, tol_g)

    # Integration-by-parts.
    @test abs(s(sum(fdg)) - (feval(fg, dom[2]) - feval(fg, dom[1]) - s(sum(gdf)))) <
          maximum([tol_fdg; tol_fg; tol_gdf])

    # Fundamental Theorem of Calculus.
    @test abs(s(sum(df)) - (feval(f, dom[2]) - feval(f, dom[1]))) < max(tol_df, tol_f)
    @test abs(s(sum(dg)) - (feval(g, dom[2]) - feval(g, dom[1]))) < max(tol_dg, tol_g)

    # Check operation for array-valued bndfun objects.
    f = bndfun(x -> [sin(x), x^2, exp(im * x)], MStruct(domain = dom), pref)
    I = sum(f)
    I_exact = [(cos(dom[1]) - cos(dom[2])) (dom[2]^3 - dom[1]^3) / 3 im * (exp(im * dom[1]) - exp(im * dom[2]))]
    @test maximum(abs.(I - I_exact)) < 10 * vsm(f) * eps()

    # DIM option with array-valued input.
    g = sum(f, 2)
    h = x -> sin(x) + x^2 + exp(im * x)
    @test norm(feval(g, x) - h.(x), Inf) < 10 * vsm(g) * eps()

    # DIM option with non-array-valued input should leave everything as it
    # was.
    h = bndfun(x -> cos(x), MStruct(domain = dom), pref)
    sumh2 = sum(h, 2)
    @test all(feval(h, x) .== feval(sumh2, x))

    # Test on singular function:

    pow = -0.5
    op = x -> mpower(x - dom[1], pow) * sin(x)
    pref.blowup = true
    data = MStruct()
    data.domain = dom
    data.exponents = [pow, 0]
    f = bndfun(op, data, pref)
    I = s(sum(f))
    I_exact = -1.92205524578386613
    @test abs(I - I_exact) < 200 * eps() * abs(I_exact)
end
