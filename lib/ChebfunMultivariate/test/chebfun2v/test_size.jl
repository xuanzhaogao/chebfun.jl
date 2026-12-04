# Port of tests/chebfun2v/test_size.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/size" begin
    # Check two components:
    F = chebfun2v((x, y) -> cos(x), (x, y) -> sin(y))
    @test all(collect(size(F)) .== [2, Inf, Inf])
    @test size(F, 1) == 2
    @test size(F, 2) == Inf
    @test size(F, 3) == Inf

    # Check three components:
    F = chebfun2v((x, y) -> cos(x), (x, y) -> sin(y), (x, y) -> cos(x))
    @test all(collect(size(F)) .== [3, Inf, Inf])
    @test size(F, 1) == 3
    @test size(F, 2) == Inf
    @test size(F, 3) == Inf
end
