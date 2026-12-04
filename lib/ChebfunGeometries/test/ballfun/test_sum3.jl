# Port of tests/ballfun/test_sum3.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/sum3" begin
    pref = chebfunpref()
    tol = 1e4 * pref.techPrefs.chebfuneps

    # Example 1
    f = ballfun((r, lam, th) -> 1, "spherical")
    I = sum3(f)
    exact = 4 * pi / 3
    @test abs(I - exact) < tol

    # Example 2
    f = ballfun((x, y, z) -> x + 1)
    I = sum3(f)
    exact = 4 * pi / 3
    @test abs(I - exact) < tol

    # Example 3
    f = ballfun((x, y, z) -> x^2)
    I = sum3(f)
    exact = 4 * pi / 15
    @test abs(I - exact) < tol
end
