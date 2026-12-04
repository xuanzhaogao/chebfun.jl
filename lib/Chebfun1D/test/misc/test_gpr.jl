# Port of tests/misc/test_gpr.m
# (Julia's random streams differ from MATLAB's; the data are drawn with the
# same distributions.)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using Statistics: std
using ChebfunCore: linspace

@testset "misc/gpr" begin
    # set a seed for the RNG:
    seedRNG(23411)
    # Generate a few random points to use as test values:
    xx = linspace(-1, 1, 10) .+ 2e-2 .* randn(10)
    # The values to match
    yy = exp.(xx) .* sin.(2 .* xx)

    f, _, fsamples = gpr(xx, yy, "samples", 2; nargout = 3)

    # Test the accuracy of the posterior mean:
    err = norm(f(xx) - yy, Inf)
    @test err < 1e-6

    # Test the accuracy of the samples:
    err = norm(vec(fsamples(xx, 1)) - yy, Inf)
    @test err < 5e-4

    err = norm(vec(fsamples(xx, 2)) - yy, Inf)
    @test err < 5e-4

    # Test adding noise to the data:
    yy = yy .+ 0.1 .* randn(size(yy))
    f = gpr(xx, yy, "noise", 0.1)
    @test std(f(xx) - yy) < 0.25

    # Test horizontal scale (small interval):
    xx = 2e-100 .* xx .- 1e-100
    yy = randn(10)
    f = gpr(xx, yy)
    err = norm(f(xx) - yy, Inf)
    @test err < 1e-6

    # Test vertical scale (big function) and horizontal scale(small interval):
    yy = 1e100 .* randn(10)
    f = gpr(xx, yy)
    err = norm((f(xx) - yy) ./ yy, Inf)
    @test err < 1e-6

    # Test vertical scale (big function, fixed hyperparameter(s)):
    xx = linspace(-1, 1, 10)
    yy = 1e100 .* sin.(3 .* xx) .* exp.(xx)
    f = gpr(xx, yy, "sigma", 1e100, "L", 0.1)
    err = norm((f(xx) - yy) ./ yy, Inf)
    @test err < 1e-10

    f = gpr(xx, yy, "sigma", 1e100)
    err = norm((f(xx) - yy) ./ yy, Inf)
    @test err < 1e-10

    f = gpr(xx, yy, "L", 0.1)
    err = norm((f(xx) - yy) ./ yy, Inf)
    @test err < 1e-10

    f = gpr(xx, yy)
    err = norm((f(xx) - yy) ./ yy, Inf)
    # (MATLAB: pass(10) = err < 1e-10 fails on the GitHub CI for R2025a (Issue
    # #2470); the tolerance was dramatically loosened there.)
    @test err < 1e-3

    # Test vertical scale (big function):
    x = collect(1.0:5) .^ 2; y = sin.(x)
    S = 1e50
    f = gpr(x, y)
    ybig = S .* y
    fbig = gpr(x, ybig)
    err = norm(f - fbig / S)
    @test err < 5e-14

    # Test vertical scale (small function):
    ysmall = y ./ S
    fsmall = gpr(x, ysmall)
    err = norm(f - S * fsmall)
    @test err < 5e-14

    # Test horizontal scale (big interval):
    x = collect(1.0:5) .^ 2; y = sin.(x)
    S = 1e50
    f = gpr(x, y)
    xbig = S .* x
    fbig = gpr(xbig, y)
    xx = linspace(1, 25)
    err = norm(f(xx) - fbig(S .* xx))
    @test err < 5e-14

    # Test horizontal scale (small interval):
    xsmall = x ./ S
    fsmall = gpr(xsmall, y)
    xx = linspace(1, 25)
    err = norm(f(xx) - fsmall(xx ./ S))
    @test err < 5e-14

    # Test periodic version of the code:
    N = 40
    xx = linspace(-1, 1, N)
    xx[2:end-1] = xx[2:end-1] .+ 1e-3 .* randn(N - 2)
    # The values to match

    yy = exp.(sin.(pi .* xx))

    f, _, fsamples = gpr(xx, yy, "domain", [-1, 1], "trig", "samples", 2; nargout = 3)

    err = norm(f(xx) - yy, Inf)
    @test err < 1e-6

    # Test the accuracy of the samples:
    err = norm(vec(fsamples(xx, 1)) - yy, Inf)
    @test err < 5e-4

    err = norm(vec(fsamples(xx, 2)) - yy, Inf)
    @test err < 5e-4

    # Test vertical scale (big function):
    x = collect(1.0:5) .^ 2; y = sin.(x)
    S = 1e50
    f = gpr(x, y, "trig")
    ybig = S .* y
    fbig = gpr(x, ybig, "trig")
    err = norm(f - fbig / S)
    @test err < 5e-14

    # Test vertical scale (small function):
    ysmall = y ./ S
    fsmall = gpr(x, ysmall, "trig")
    err = norm(f - S * fsmall)
    @test err < 5e-14

    # Test horizontal scale (big interval):
    x = collect(1.0:5) .^ 2; y = sin.(x)
    S = 1e50
    f = gpr(x, y, "trig")
    xbig = S .* x
    fbig = gpr(xbig, y, "trig")
    xx = linspace(1, 25)
    err = norm(f(xx) - fbig(S .* xx))
    @test err < 5e-14

    # Test horizontal scale (small interval):
    xsmall = x ./ S
    fsmall = gpr(xsmall, y, "trig")
    xx = linspace(1, 25)
    err = norm(f(xx) - fsmall(xx ./ S))
    @test err < 5e-14
end
