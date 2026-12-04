using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_max.m
@testset "chebfun2/max" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps
    f = chebfun2((x, y) -> cos(x * y))
    g = chebfun(x -> 1 + 0 * x)
    h1 = max(f)
    h2 = max(f, [])
    h3 = max(f, [], 2)
    h4 = max(f, [], 3)
    @test norm(h1 - g') < tol
    @test norm(h2 - g') < tol
    @test norm(h3 - g) < tol
    @test norm(h4 - f) < tol
    f = chebfun2((x, y) -> x, [-2, 3, -4, 10])
    h1 = max(f)
    h2 = max(f, [])
    h3 = max(f, [], 2)
    h4 = max(f, [], 3)
    @test norm(h1 - chebfun(x -> x, [-2, 3])') < tol
    @test norm(h2 - chebfun(x -> x, [-2, 3])') < tol
    @test norm(h3 - chebfun(x -> 3 + 0 * x, [-4, 10])) < 1e12 * tol
    @test norm(h4 - f) < tol
end
