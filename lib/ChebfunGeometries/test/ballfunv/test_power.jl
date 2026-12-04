# Port of tests/ballfunv/test_power.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfunv/power" begin
    pref = chebfunpref()
    tol = 1e4 * pref.techPrefs.chebfuneps

    f = ballfun((x, y, z) -> cos(x * y) * z)
    zero = ballfun((x, y, z) -> 0)
    one = ballfun((r, lam, th) -> 1)

    # Example 1:
    F = ballfunv(f, zero, zero)
    n = 2
    H = power(F, n)
    Hexact = ballfunv(power(f, n), zero, zero)
    @test norm(H - Hexact) < tol

    # Example 3:
    F = ballfunv(f, 2 * f, 3 * f)
    n = 0
    H = power(F, n)
    Hexact = ballfunv(one, one, one)
    @test norm(H - Hexact) < tol

    # Example 3:
    F = ballfunv(f, 2 * f, 3 * f)
    n = 3
    H = power(F, n)
    Hexact = ballfunv(power(f, 3), 8 * power(f, 3), 27 * power(f, 3))
    @test norm(H - Hexact) < tol
    @test_throws ChebfunCore.ChebfunError power(F, chebfun2(2))
end
