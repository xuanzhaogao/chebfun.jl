# Port of tests/ballfun/test_sum2.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/sum2" begin
    pref = chebfunpref()
    tol = 1e4 * pref.techPrefs.chebfuneps

    # Example 1
    f = ballfun((r, lam, th) -> 1, "spherical")
    ff = sum2(f, [2, 3])
    g = chebfun(r -> 4 * pi)
    @test norm(ff - g) < tol

    # Example 2
    f = ballfun((r, lam, th) -> r * cos(lam) * sin(th), "spherical")
    ff = sum2(f, [3, 2])
    g = chebfun(r -> 0)
    @test norm(ff - g) < tol

    # Example 3
    f = ballfun((r, lam, th) -> r * sin(th) * cos(lam), "spherical")
    ff = sum2(f, [1, 3])
    g = chebfun(lam -> cos(lam) * pi / 8, [-pi, pi], "trig")
    @test norm(ff - g) < tol
end
