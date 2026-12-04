# Port of tests/chebfun3/test_fevalt.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun3/fevalt" begin
    pref = chebfunpref()
    tol = 1e4 * pref.cheb3Prefs.chebfun3eps
    ndgrid3(x, y, z) = ([x[i] for i in eachindex(x), j in eachindex(y), k in eachindex(z)],
                        [y[j] for i in eachindex(x), j in eachindex(y), k in eachindex(z)],
                        [z[k] for i in eachindex(x), j in eachindex(y), k in eachindex(z)])

    ff = (x, y, z) -> cos(x) + sin(x * y) + sin(z * x)
    f = chebfun3(ff)
    seedRNG(42)
    x = rand(10); y = rand(10); z = rand(10)
    F = fevalt(f, x, y, z)
    xx, yy, zz = ndgrid3(x, y, z)
    Fexact = ff.(xx, yy, zz)
    @test norm(vec(Fexact) - vec(F)) < tol * vscale(f)

    dom = [-1, 1, -pi / 3, pi / 3, -2, 0]
    f = chebfun3(ff, dom)
    x = chebpts(20, dom[1:2]); y = chebpts(20, dom[3:4]); z = chebpts(20, dom[5:6])
    F = fevalt(f, x, y, z)
    xx, yy, zz = ndgrid3(x, y, z)
    Fexact = ff.(xx, yy, zz)
    @test norm(vec(Fexact) - vec(F)) < tol * vscale(f)

    ff = (x, y, z) -> sin(pi * (x + y + z))
    f = chebfun3(ff, "trig")
    x = ChebfunCore.linspace(-1, 1, 20); y = x; z = x
    F = fevalt(f, x, y, z)
    xx, yy, zz = ndgrid3(x, y, z)
    Fexact = ff.(xx, yy, zz)
    @test norm(vec(F) - vec(Fexact)) < tol * vscale(f)
end
