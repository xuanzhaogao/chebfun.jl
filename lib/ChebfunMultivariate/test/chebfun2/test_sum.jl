using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_sum.m
@testset "chebfun2/sum" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps
    # Example from wiki: http://en.wikipedia.org/wiki/Multiple_integral#Double_integral
    f = "x.^2 + 4*y"
    f = chebfun2(f, [11, 14, 7, 10])
    exact = 1719
    @test abs(integral2(f) - exact) < 30 * tol
    # check syntax as well.
    f = chebfun2((x, y) -> x)
    @test norm(sum(f) - chebfun(x -> 2 * x)') < tol
    @test norm(sum(f, 1) - sum(f)) < 10 * eps()
    @test norm(sum(f, 2)) < 10 * eps()
    # On different domains.
    f = chebfun2((x, y) -> y, [0, 1, -pi, pi])
    @test norm(sum(f)) < 10 * eps()
    @test norm(sum(f, 1) - sum(f)) < tol
    @test norm(sum(f, 2) - chebfun(x -> x, [-pi, pi])) < tol
end
