# Port of tests/spherefun/test_iszero.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefun/iszero" begin
    f = spherefun((x, y, z) -> 0 + 0 * x)
    @test iszero(f)
    f = spherefun((x, y, z) -> cos(x))
    @test !iszero(f)
end
