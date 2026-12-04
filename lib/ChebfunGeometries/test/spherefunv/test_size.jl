# Port of tests/spherefunv/test_size.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefunv/size" begin
    # Test size

    # Check three components, which is all that is allowed right now
    F = spherefunv((x, y, z) -> cos(x), (x, y, z) -> sin(y), (x, y, z) -> cos(1 + z))
    @test all(collect(size(F)) .== [3, Inf, Inf])
    @test size(F, 1) == 3
    @test size(F, 2) == Inf
    @test size(F, 3) == Inf
end
