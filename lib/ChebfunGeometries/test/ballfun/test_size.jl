# Port of tests/ballfun/test_size.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/size" begin
    pref = chebfunpref()
    tol = 1e4 * pref.techPrefs.chebfuneps

    # Example 1
    f = ballfun((x, y, z) -> 1)
    @test size(f) == (1, 1, 1)

    # Example 2
    f = ballfun((x, y, z) -> x)
    @test size(f) == (2, 3, 3)
end
