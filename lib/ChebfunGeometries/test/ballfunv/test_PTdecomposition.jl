# Port of tests/ballfunv/test_PTdecomposition.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfunv/PTdecomposition" begin
    pref = chebfunpref()
    tol = 1e5 * pref.techPrefs.chebfuneps

    # Example 1 :
    p = ballfun((r, lam, th) -> cos(r^2 * sin(th)^2 * cos(lam) * sin(lam)), "spherical")
    t = ballfun((r, lam, th) -> sin(r^2 * sin(th) * cos(th) * sin(lam)), "spherical")
    V = ballfunv_PT2ballfunv(p, t)
    p2, t2 = PTdecomposition(V)
    @test norm(diff(p, 2, "spherical") - diff(p2, 2, "spherical")) < tol
    @test norm(diff(p, 3, "spherical") - diff(p2, 3, "spherical")) < tol
    @test norm(diff(t, 2, "spherical") - diff(t2, 2, "spherical")) < tol
    @test norm(diff(t, 3, "spherical") - diff(t2, 3, "spherical")) < tol

    # Example 2 :
    p = ballfun((x, y, z) -> x^2 + y * z)
    t = ballfun((x, y, z) -> x * y * z)
    V = ballfunv_PT2ballfunv(p, t)
    p2, t2 = PTdecomposition(V)
    @test norm(diff(p, 2, "spherical") - diff(p2, 2, "spherical")) < tol
    @test norm(diff(p, 3, "spherical") - diff(p2, 3, "spherical")) < tol
    @test norm(diff(t, 2, "spherical") - diff(t2, 2, "spherical")) < tol
    @test norm(diff(t, 3, "spherical") - diff(t2, 3, "spherical")) < tol
end
