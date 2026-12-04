# Port of tests/chebfun3/test_max2.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/max2" begin
    pref = chebfunpref()
    tol = 1e7 * pref.cheb3Prefs.chebfun3eps
    f = chebfun3((x, y, z) -> cos(x * y * z))
    g = chebfun(x -> 1 + 0 * x)
    h1 = max2(f)
    h2 = max2(f, [])
    h3 = max2(f, [], [1, 2])
    h4 = max2(f, [], [2, 1])
    h5 = max2(f, [], [1, 3])
    h6 = max2(f, [], [3, 1])
    h7 = max2(f, [], [2, 3])
    h8 = max2(f, [], [3, 2])
    @test norm(h1 - g) < tol
    @test norm(h2 - g) < tol
    @test norm(h3 - g) < tol
    @test norm(h4 - g) < tol
    @test norm(h5 - g) < tol
    @test norm(h6 - g) < tol
    @test norm(h7 - g) < tol
    @test norm(h8 - g) < tol
end
