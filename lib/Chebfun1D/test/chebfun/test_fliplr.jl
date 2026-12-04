# Port of tests/chebfun/test_fliplr.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra
using ChebfunCore: mpower

@testset "chebfun/fliplr" begin
    # Get preferences.
    pref = chebfunpref()
    pref.splitting = true

    # Generate a few random points in [-1 1] to use as test values.
    seedRNG(7681)
    xr = 2 .* rand(50) .- 1

    # Check the empty input case.
    @test isempty(fliplr(chebfun()))

    # Check behavior for row chebfuns.
    f = chebfun(x -> sin(x) * abs(x - 0.1), [-1, 0.1, 1], pref)
    ff = fliplr(transpose(f))
    ff_exact = x -> permutedims(sin.(-x) .* abs.(-x .- 0.1))
    err = feval(ff, xr) - ff_exact(xr)
    @test norm(vec(err), Inf) < 10 * vscale(ff) * eps()
    @test isequal(fliplr(ff), transpose(f))

    g = chebfun(x -> [sin(x) * abs(x - 0.1), cos(x) * sign(x + 0.2)], [-1, -0.2, 0.1, 1], pref)
    gg = fliplr(transpose(g))
    gg_exact = x -> permutedims([sin.(-x) .* abs.(-x .- 0.1) cos.(-x) .* sign.(-x .+ 0.2)])
    err = feval(gg, xr) - gg_exact(xr)
    @test norm(vec(err), Inf) < 1e2 * vscale(gg) * eps()
    @test isequal(fliplr(gg), transpose(g))

    ## Check behavior for column chebfuns.
    ff = fliplr(f)
    ff_exact = x -> sin.(x) .* abs.(x .- 0.1)
    err = feval(ff, xr) - ff_exact(xr)
    @test norm(vec(err), Inf) < 10 * vscale(ff) * eps()
    @test isequal(fliplr(ff), f)

    gg = fliplr(g)
    gg_exact = x -> [cos.(x) .* sign.(x .+ 0.2) sin.(x) .* abs.(x .- 0.1)]
    err = feval(gg, xr) - gg_exact(xr)
    @test norm(vec(err), Inf) < 1e2 * vscale(gg) * eps()
    @test isequal(fliplr(gg), g)

    ## Test on singular function - A column CHEBFUN:

    # Set the domain:
    dom = [-2, 7]

    # Generate a few random points to use as test values.
    seedRNG(6178)
    x = (dom[2] - dom[1]) .* rand(100) .+ dom[1]

    pow = -0.5
    op = x -> mpower(x - dom[1], pow) * sin(100x) * mpower(x - dom[2], pow)
    f = chebfun(op, dom, "exps", [pow, pow], "splitting", "on")
    g = fliplr(f)
    vals_f = feval(f, x)
    vals_g = feval(g, x)
    err = vals_f - vals_g
    @test norm(err, Inf) < eps() * norm(vals_f, Inf)

    ## Test on singular function - a row CHEBFUN:

    # Set the domain:
    dom = [-2, 7]

    # Generate a few random points to use as test values.
    seedRNG(6178)
    x = (dom[2] - dom[1]) .* rand(100) .+ dom[1]

    pow1 = -0.5
    pow2 = -0.5
    op = x -> mpower(x - dom[1], pow1) * sin(100x) * mpower(x - dom[2], pow2)
    opflip = x -> mpower(dom[1] - x, pow1) * sin(100 * (sum(dom) - x)) * mpower(dom[2] - x, pow2)

    f = chebfun(op, dom, "exps", [pow1, pow2], "splitting", "off")
    f = transpose(f)
    g = fliplr(f)
    vals_g = feval(g, x)
    vals_exact = permutedims(opflip.(x))
    err = vals_g - vals_exact
    @test norm(err, Inf) < 1e4 * eps() * norm(vals_exact, Inf)
end
