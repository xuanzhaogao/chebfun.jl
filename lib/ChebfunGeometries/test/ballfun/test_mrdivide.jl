# Port of tests/ballfun/test_mrdivide.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/mrdivide" begin
    pref = chebfunpref()
    tol = 1e4 * pref.techPrefs.chebfuneps

    # Example 1
    f = ballfun((x, y, z) -> x + y)
    g = f / 2
    exact = ballfun((x, y, z) -> (x + y) / 2)
    @test norm(g - exact) < tol

    # Example 2
    f = ballfun((x, y, z) -> x * z)
    g = f / (-3)
    exact = ballfun((x, y, z) -> -x * z / 3)
    @test norm(g - exact) < tol

    # Example 3
    f = ballfun((x, y, z) -> y)
    g = f / 1im
    exact = ballfun((x, y, z) -> -1im * y)
    @test norm(g - exact) < tol
end
