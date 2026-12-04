# Port of tests/ballfun/test_plus.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/plus" begin
    pref = chebfunpref()
    tol = 1e4 * pref.techPrefs.chebfuneps

    # Example 1
    f = ballfun(ones(21, 20, 22))
    V1 = ChebfunCore.coeffs2vals(BallFun, f.coeffs)
    g = f + f
    V2 = ChebfunCore.coeffs2vals(BallFun, g.coeffs)
    @test norm(vec(V2) - 2 * vec(V1), Inf) < tol

    # Example 2
    f = ballfun((x, y, z) -> x^2 * cos(y) - 1)
    g = f + 1
    exact = ballfun((x, y, z) -> x^2 * cos(y))
    @test norm(g - exact) < tol

    # Example 3
    f = ballfun((x, y, z) -> y * sin(z))
    g = 3 + f
    exact = ballfun((x, y, z) -> y * sin(z) + 3)
    @test norm(g - exact) < tol

    # Example 4
    f = ballfun((x, y, z) -> x * sin(z)^2 * cos(y))
    g = 3 + f + 2
    exact = ballfun((x, y, z) -> x * sin(z)^2 * cos(y) + 5)
    @test norm(g - exact) < tol

    # Example 5
    f = ballfun((r, lam, th) -> 1)
    g = f + f
    exact = ballfun((r, lam, th) -> 2)
    @test norm(g - exact) < tol

    # Example 6
    f = ballfun(0) + 1
    exact = ballfun(1)
    @test norm(f - exact) < tol
end
