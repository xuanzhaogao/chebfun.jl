# Port of tests/ballfunv/test_cross.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfunv/cross" begin
    pref = chebfunpref()
    tol = 1e2 * pref.techPrefs.chebfuneps

    f = ballfun((r, lam, th) -> 1, "spherical")
    zero = ballfun((x, y, z) -> 0)

    # Example 1:
    F = ballfunv(f, zero, zero)
    G = ballfunv(zero, f, zero)
    H = cross(F, G)
    Hexact = ballfunv(zero, zero, f)
    @test norm(H - Hexact) < tol

    # Example 2:
    F = ballfunv(f, zero, zero)
    G = ballfunv(f, zero, zero)
    H = cross(F, G)
    Hexact = ballfunv(zero, zero, zero)
    @test norm(H - Hexact) < tol

    # Example 3:
    F = ballfunv(zero, zero, f)
    G = ballfunv(zero, f, zero)
    H = cross(F, G)
    Hexact = ballfunv(-f, zero, zero)
    @test norm(H - Hexact) < tol
end
