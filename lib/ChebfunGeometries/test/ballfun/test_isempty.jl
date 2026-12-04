# Port of tests/ballfun/test_isempty.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/isempty" begin
    pref = chebfunpref()
    tol = 1e2 * pref.techPrefs.chebfuneps

    # Example 1
    f = ballfun()
    @test isempty(f)

    # Example 2
    f = ballfun(Float64[])
    @test isempty(f)
end
