# Port of tests/ballfun/test_sin.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/sin" begin
    pref = chebfunpref()
    tol = 1e4 * pref.techPrefs.chebfuneps

    # Example 1
    f = sin(ballfun((x, y, z) -> x * y * z))
    exact = ballfun((x, y, z) -> sin(x * y * z))
    @test norm(f - exact) < tol
end
