# Port of tests/chebfun3/test_chebpts3.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/chebpts3" begin
    pref = chebfunpref()
    tol = 10 * pref.cheb3Prefs.chebfun3eps
    ndgrid3(x, y, z) = ([x[i] for i in eachindex(x), j in eachindex(y), k in eachindex(z)],
                        [y[j] for i in eachindex(x), j in eachindex(y), k in eachindex(z)],
                        [z[k] for i in eachindex(x), j in eachindex(y), k in eachindex(z)])

    # One argument:
    n = 10
    xx1, yy1, zz1 = chebpts3(n)
    dom = [-1, 1]
    x = chebpts(n, dom); y = chebpts(n, dom); z = chebpts(n, dom)
    xx2, yy2, zz2 = ndgrid3(x, y, z)
    @test norm(vec(xx1) - vec(xx2)) < tol
    @test norm(vec(yy1) - vec(yy2)) < tol
    @test norm(vec(zz1) - vec(zz2)) < tol

    # Three arguments:
    m = 10; n = 7; p = 12
    xx1, yy1, zz1 = chebpts3(m, n, p)
    x = chebpts(m, dom); y = chebpts(n, dom); z = chebpts(p, dom)
    xx2, yy2, zz2 = ndgrid3(x, y, z)
    @test norm(vec(xx1) - vec(xx2)) < tol
    @test norm(vec(yy1) - vec(yy2)) < tol
    @test norm(vec(zz1) - vec(zz2)) < tol

    # Four arguments:
    dom = [-2, 1, -1, 2, -5, -3]
    xx1, yy1, zz1 = chebpts3(m, n, p, dom)
    x = chebpts(m, dom[1:2]); y = chebpts(n, dom[3:4]); z = chebpts(p, dom[5:6])
    xx2, yy2, zz2 = ndgrid3(x, y, z)
    @test norm(vec(xx1) - vec(xx2)) < tol
    @test norm(vec(yy1) - vec(yy2)) < tol
    @test norm(vec(zz1) - vec(zz2)) < tol

    # Five arguments:
    kind = 1
    xx1, yy1, zz1 = chebpts3(m, n, p, dom, kind)
    x = chebpts(m, dom[1:2], kind); y = chebpts(n, dom[3:4], kind); z = chebpts(p, dom[5:6], kind)
    xx2, yy2, zz2 = ndgrid3(x, y, z)
    @test norm(vec(xx1) - vec(xx2)) < tol
    @test norm(vec(yy1) - vec(yy2)) < tol
    @test norm(vec(zz1) - vec(zz2)) < tol
end
