# Port of tests/ballfun/test_imag.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/imag" begin
    pref = chebfunpref()
    tol = 1e4 * pref.techPrefs.chebfuneps

    # Example 1
    f = imag(ballfun((x, y, z) -> x + 1im * y * z))
    exact = ballfun((x, y, z) -> y * z)
    @test norm(f - exact) < tol

    # Example 2
    f = imag(ballfun((x, y, z) -> y))
    exact = ballfun((x, y, z) -> 0)
    @test norm(f - exact) < tol
end
