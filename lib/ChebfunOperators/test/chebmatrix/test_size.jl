# Port of tests/chebmatrix/test_size.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebmatrix/size" begin
    # Create some CHEBMATRIX objects and check their sizes:
    x = chebfun(x -> x)
    D = operatorBlock_diff()
    S = functionalBlock_sum()

    ff = chebmatrix([x x x])
    A = [[D D D]; [S S S]]
    B = [[D x]; [S 1]]

    @test all(size(ff) .== (1, 3))
    @test all(size(ff') .== (3, 1))
    @test all(size(A) .== (2, 3))
    @test all(size(A') .== (3, 2))
    @test all(size(B) .== (2, 2))
    @test all(size(B) .== (2, 2))
end
