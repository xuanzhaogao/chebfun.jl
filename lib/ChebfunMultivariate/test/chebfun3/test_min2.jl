# Port of tests/chebfun3/test_min2.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/min2" begin
    pref = chebfunpref()
    tol = 1e12 * pref.cheb3Prefs.chebfun3eps
    f = chebfun3((x, y, z) -> x^2 + y^2 + z^2)
    g = chebfun(z -> z^2)
    h1 = min2(f)
    h2 = min2(f, [])
    h3 = min2(f, [], [1, 2])
    h4 = min2(f, [], [2, 1])
    h5 = min2(f, [], [1, 3])
    h6 = min2(f, [], [2, 3])
    @test norm(h1 - g) < tol
    @test norm(h2 - g) < tol
    @test norm(h3 - g) < tol
    @test norm(h4 - g) < tol
    @test norm(h5 - g) < tol
    @test norm(h6 - g) < tol
end
