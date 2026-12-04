# Port of tests/chebfun3t/test_feval.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace

@testset "chebfun3t/feval" begin
    # Test CHEBFUN3T/FEVAL
    pref = chebfunpref()
    tol = 100 * pref.cheb3Prefs.chebfun3eps

    # MATLAB meshgrid (y varies along dim 1, x along dim 2) and ndgrid:
    meshgrid3(x, y, z) = ([x[j] for i in eachindex(y), j in eachindex(x), k in eachindex(z)],
                          [y[i] for i in eachindex(y), j in eachindex(x), k in eachindex(z)],
                          [z[k] for i in eachindex(y), j in eachindex(x), k in eachindex(z)])
    ndgrid3(x, y, z) = ([x[i] for i in eachindex(x), j in eachindex(y), k in eachindex(z)],
                        [y[j] for i in eachindex(x), j in eachindex(y), k in eachindex(z)],
                        [z[k] for i in eachindex(x), j in eachindex(y), k in eachindex(z)])

    Random.seed!(42)

    f = chebfun3t((x, y, z) -> x, [-1, 2, -pi / 2, pi, -3, 1])
    @test abs(f(0, 0, 0)) < tol * f.vscale

    @test abs(f(pi / 6, pi / 12, -1) - pi / 6) < tol * f.vscale

    f = chebfun3t((x, y, z) -> y, [-1, 2, -pi / 2, pi, -3, 1])
    @test abs(f(0, 0, 0)) < tol

    @test abs(f(pi / 6, pi / 12, -1) - pi / 12) < tol * f.vscale

    f = chebfun3t((x, y, z) -> z, [-1, 2, -pi / 2, pi, -3, 1])
    @test abs(f(0, 0, 0)) < tol

    @test abs(f(pi / 6, pi / 12, -1) + 1) < tol * f.vscale

    # some harder tests.
    f = (x, y, z) -> cos(x) + sin(x * y) + sin(z * x)
    g = chebfun3t(f)
    pts = 2 * rand(3) .- 1
    @test abs(f(pts[1], pts[2], pts[3]) - g(pts[1], pts[2], pts[3])) < tol * g.vscale

    # Are we evaluating on arrays correctly?
    r = rand(10)
    s = rand(10)
    t = rand(10)
    rr, ss, tt = meshgrid3(r, s, t)
    @test maximum(abs.(f.(r, s, t) - g(r, s, t))) < tol * g.vscale

    @test maximum(abs.(f.(rr, ss, tt) - g(rr, ss, tt))) < tol * g.vscale

    # Does this work off [-1,1]^2
    g = chebfun3t(f, [-pi / 6, pi / 2, -pi / 12, sqrt(3), -3, 1]) # strange domain.
    r = 0.126986816293506; s = 0.632359246225410; t = 0.351283361405006
    # three fixed random number in domain.
    @test abs(f(r, s, t) - g(r, s, t)) < tol * g.vscale

    # Are we evaluating on arrays correctly
    @test abs(f(r, s, t) - g(r, s, t)) < tol * g.vscale

    @test maximum(abs.(f.(rr, ss, tt) - g(rr, ss, tt))) < tol * g.vscale

    # vector inputs
    ff = (x, y, z) -> sin(pi * (x + y + z))
    f = chebfun3t(ff)
    xx = linspace(-1, 1, 100)
    yy = linspace(-1, 1, 100)
    zz = linspace(-1, 1, 100)
    F = f(xx, yy, zz)
    FF = ff.(xx, yy, zz)
    @test norm(vec(F) - vec(FF)) < 100 * tol

    # random vector inputs
    ff = (x, y, z) -> sin(pi * (x + y + z))
    f = chebfun3t(ff)
    xx = rand(100)
    yy = rand(100)
    zz = rand(100)
    F = f(xx, yy, zz)
    FF = ff.(xx, yy, zz)
    @test norm(F - FF) < 100 * tol

    # meshgrid
    ff = (x, y, z) -> sin(pi * (x + y + z))
    f = chebfun3t(ff)
    v = linspace(-1, 1, 100)
    xx, yy, zz = meshgrid3(v, v, v)
    F = f(xx, yy, zz)
    FF = ff.(xx, yy, zz)
    @test norm(vec(F) - vec(FF)) < 100 * tol

    # ndgrid
    ff = (x, y, z) -> sin(pi * (x + y + z))
    f = chebfun3t(ff)
    xx, yy, zz = ndgrid3(v, v, v)
    F = f(xx, yy, zz)
    FF = ff.(xx, yy, zz)
    @test norm(vec(F) - vec(FF)) < 100 * tol

    # random tensor inputs
    ff = (x, y, z) -> sin(pi * (x + y + z))
    f = chebfun3t(ff)
    xx = rand(10, 20, 30)
    yy = rand(10, 20, 30)
    zz = rand(10, 20, 30)
    F = f(xx, yy, zz)
    FF = ff.(xx, yy, zz)
    @test norm(vec(F) - vec(FF)) < 100 * tol
end
