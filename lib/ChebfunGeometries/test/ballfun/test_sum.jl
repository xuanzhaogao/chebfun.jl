# Port of tests/ballfun/test_sum.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/sum" begin
    pref = chebfunpref()
    tol = 1e4 * pref.techPrefs.chebfuneps

    ## Integrate over r
    # Example 1
    f = ballfun((r, lam, th) -> r * cos(lam) * sin(th), "spherical")
    @test (g = sum(f, 1); exact = spherefun((lam, th) -> cos(lam) * sin(th) / 4);
                  norm(g - exact) < tol)

    # Example 2
    f = ballfun((r, lam, th) -> 1, "spherical")
    @test (g = sum(f, 1); exact = spherefun((lam, th) -> 1 / 3); norm(g - exact) < tol)

    ## Integrate over lambda
    # Example 3
    f = ballfun((r, lam, th) -> (r * sin(lam) * sin(th))^2, "spherical")
    @test (g = sum(f, 2); exact = diskfun((th, r) -> pi * r^2 * sin(th)^2, "polar");
                  norm(g - exact) < tol)

    ## Integrate over theta
    # Example 4
    f = ballfun((r, lam, th) -> r * cos(lam) * sin(th), "spherical")
    @test (g = sum(f, 3); exact = diskfun((lam, r) -> r * cos(lam) * pi / 2, "polar");
                  norm(g - exact) < tol)
end
