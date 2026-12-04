# Port of tests/ballfun/test_iszero.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/iszero" begin
    pref = chebfunpref()

    # Test with function 1-1
    f = ballfun(ones(21, 20, 22))
    g = f - f
    @test iszero(g)

    # Test with function 10^-20
    f = ballfun(10^(-20.0))
    @test iszero(f) == false

    # Test with function 0
    f = ballfun(0)
    @test iszero(f)
end
