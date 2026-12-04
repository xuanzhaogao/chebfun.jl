# Port of tests/ballfun/test_tanh.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/tanh" begin
    pref = chebfunpref()
    tol = 1e4 * pref.techPrefs.chebfuneps

    # Example 1
    f = tanh(ballfun((x, y, z) -> cos(x * z)))
    exact = ballfun((x, y, z) -> tanh(cos(x * z)))
    @test norm(f - exact) < tol
end
