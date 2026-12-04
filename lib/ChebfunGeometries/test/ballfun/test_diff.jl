# Port of tests/ballfun/test_diff.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/diff" begin
    pref = chebfunpref()
    tol = 1e2 * pref.techPrefs.chebfuneps

    # Example 1 : dx
    f = ballfun((r, lam, th) -> r * sin(th) * cos(lam), "spherical")
    g = diff(f, 1)
    exact = ballfun((r, lam, th) -> 1, "spherical")
    @test norm(g - exact) < tol

    # Example 2 : dx
    f = ballfun((r, lam, th) -> r^2 * sin(th)^2 * cos(lam)^2, "spherical")
    g = diff(f, 1)
    exact = ballfun((r, lam, th) -> 2 * r * sin(th) * cos(lam), "spherical")
    @test norm(g - exact) < tol

    # Example 3 : dy
    f = ballfun((r, lam, th) -> r * sin(th) * sin(lam), "spherical")
    g = diff(f, 2)
    exact = ballfun((r, lam, th) -> 1, "spherical")
    @test norm(g - exact) < tol

    # Example 4 : dy
    f = ballfun((r, lam, th) -> r^2 * sin(th)^2 * sin(lam)^2, "spherical")
    g = diff(f, 2)
    exact = ballfun((r, lam, th) -> 2 * r * sin(th) * sin(lam), "spherical")
    @test norm(g - exact) < tol

    # Example 5 : dy^2
    f = ballfun((r, lam, th) -> r^2 * sin(th)^2 * sin(lam)^2, "spherical")
    g = diff(f, 2, 2)
    exact = ballfun((r, lam, th) -> 2, "spherical")
    @test norm(g - exact) < tol

    # Example 6 : dz
    f = ballfun((r, lam, th) -> r * cos(th), "spherical")
    g = diff(f, 3)
    exact = ballfun((r, lam, th) -> 1, "spherical")
    @test norm(g - exact) < tol

    # Example 7 : dz^2
    f = ballfun((r, lam, th) -> r^2 * cos(th)^2, "spherical")
    g = diff(f, 3, 2)
    exact = ballfun((r, lam, th) -> 2, "spherical")
    @test norm(g - exact) < tol

    # Example 8 : dx
    f = ballfun((x, y, z) -> x^2 + y^2 + z^2)
    g = diff(f, 1, 1)
    exact = ballfun((x, y, z) -> 2 * x)
    @test norm(g - exact) < tol
end
