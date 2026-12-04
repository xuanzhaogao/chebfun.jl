# Port of tests/ballfun/test_log.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/log" begin
    pref = chebfunpref()
    tol = 1e4 * pref.techPrefs.chebfuneps

    # Example 1
    f = log(ballfun((r, lam, th) -> 10, "spherical"))
    exact = ballfun((r, lam, th) -> log(10), "spherical")
    @test norm(f - exact) < tol

    # Example 2
    f = log(ballfun((x, y, z) -> exp(y)))
    exact = ballfun((x, y, z) -> y)
    @test norm(f - exact) < tol

    # Example 3
    f = log(ballfun((x, y, z) -> exp(x * z)))
    exact = ballfun((x, y, z) -> x * z)
    @test norm(f - exact) < tol
end
