using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_min.m
@testset "chebfun2/min" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps
    tol = sqrt(tol)
    f = chebfun2((x, y) -> cos(x * y))
    g = chebfun(x -> cos(x))
    h1 = min(f)
    h2 = min(f, [])
    h3 = min(f, [], 2)
    h4 = min(f, [], 3)
    @test norm(h1 - g') < tol
    @test norm(h2 - g') < tol
    @test norm(h3 - g) < tol
    @test norm(h4 - f) < tol
    f = chebfun2((x, y) -> x, [-2, 3, -4, 10])
    h1 = min(f)
    h2 = min(f, [])
    h3 = min(f, [], 2)
    h4 = min(f, [], 3)
    @test norm(h1 - chebfun(x -> x, [-2, 3])') < tol
    @test norm(h2 - chebfun(x -> x, [-2, 3])') < tol
    @test norm(h3 - chebfun(x -> -2 + 0 * x, [-4, 10])) < 10 * tol
    @test norm(h4 - f) < tol
end
