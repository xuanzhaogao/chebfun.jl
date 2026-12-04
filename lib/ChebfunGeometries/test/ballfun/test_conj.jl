# Port of tests/ballfun/test_conj.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/conj" begin
    pref = chebfunpref()
    tol = 1e2 * pref.techPrefs.chebfuneps

    # Example 1
    f = conj(ballfun((x, y, z) -> x + 1im * y))
    exact = ballfun((x, y, z) -> x - 1im * y)
    @test norm(f - exact) < tol
end
