# Port of tests/chebop2/test_adtest.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: mnorm
@testset "chebop2/adtest" begin
    # Test that the AD machinery is work correctly.
    pref = chebfunpref()
    tol = pref.cheb2Prefs.chebfun2eps

    # simple case.
    N = chebop2(u -> diffx(u, 2) + diffy(u, 2))
    @test mnorm(N.coeffs - [0 0 1; 0 0 0; 1 0 0]) < tol

    # Helmoltz
    N = chebop2(u -> diffx(u, 2) + diffy(u, 2) + pi * u)
    @test mnorm(N.coeffs - [pi 0 1; 0 0 0; 1 0 0]) < tol

    # Higher order
    N = chebop2(u -> diffx(u, 3) + diffx(diffy(u, 1), 2) + diffy(u, 2) + pi * u)
    @test mnorm(N.coeffs - [pi 0 1; 0 0 0; 0 1 0; 1 0 0]) < tol

    # Variable coefficients on zero derivatives.
    x = chebfun2((x, y) -> x)
    y = chebfun2((x, y) -> y)
    N = chebop2((x, y, u) -> diff(u, 1, 2) + diff(u, 2, 1) + x .* u)
    CC = N.coeffs
    @test norm(CC[1, 1] - x) < 10 * tol
    @test norm(CC[1, 2] - 0 * x - 1) < 20 * tol
    @test norm(CC[3, 1] - 0 * x - 1) < 20 * tol

    # Variable coefficients on derivatives
    x = chebfun2((x, y) -> x)
    y = chebfun2((x, y) -> y)
    N = chebop2((x, y, u) -> diff(u, 1, 2) + x .* diff(u, 2, 1))
    CC = N.coeffs
    @test norm(CC[3, 1] - x) < 10 * tol
    @test norm(CC[1, 2] - 0 * x - 1) < 20 * tol
    @test norm(CC[1, 1] - 0 * x) < 20 * tol
end
