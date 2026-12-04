using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_chebpts2.m
@testset "chebfun2/chebpts2" begin
    pref = chebfunpref()
    tol = 10 * pref.cheb2Prefs.chebfun2eps
    # One arguments:
    n = 10
    d = [-1, 1]
    xx1, yy1 = chebfun2_chebpts2(n)
    x = chebpts(n, d)
    y = chebpts(n, d)
    xx2, yy2 = meshgrid(x, y)
    @test opnorm(xx1 - xx2) < tol
    @test opnorm(yy1 - yy2) < tol
    # Two arguments:
    n = 10
    m = 7
    d = [-1, 1]
    xx1, yy1 = chebfun2_chebpts2(n, m)
    x = chebpts(n, d)
    y = chebpts(m, d)
    xx2, yy2 = meshgrid(x, y)
    @test opnorm(xx1 - xx2) < tol
    @test opnorm(yy1 - yy2) < tol
    # Three arguments:
    n = 10
    m = 7
    xx1, yy1 = chebfun2_chebpts2(n, m, [-2, 1, -1, 2])
    x = chebpts(n, [-2, 1])
    y = chebpts(m, [-1, 2])
    xx2, yy2 = meshgrid(x, y)
    @test opnorm(xx1 - xx2) < 10 * tol
    @test opnorm(yy1 - yy2) < tol
end
