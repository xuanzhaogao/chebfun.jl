# Port of tests/ballfun/test_real.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/real" begin
    pref = chebfunpref()
    tol = 1e4 * pref.techPrefs.chebfuneps

    # Example 1
    f = real(ballfun((x, y, z) -> x + 1im * y))
    exact = ballfun((x, y, z) -> x)
    @test norm(f - exact) < tol

    # Example 2
    f = real(ballfun((x, y, z) -> sin(z) + 1im * cos(y)))
    exact = ballfun((x, y, z) -> sin(z))
    @test norm(f - exact) < tol
end
