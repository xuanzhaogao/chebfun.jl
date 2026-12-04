# Port of tests/chebmatrix/test_length.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebmatrix/length" begin
    # Create some CHEBMATRIX objects and check their lengths:
    x = chebfun(x -> x)
    D = operatorBlock_diff()
    S = functionalBlock_sum()

    ff = chebmatrix([x x x])
    A = [[D D D]; [S S S]]
    B = [[D x]; [S 1]]

    @test all(length(ff) == 3)
    @test all(length(ff') == 3)
    @test all(length(A) == 3)
    @test all(length(A') == 3)
    @test all(length(B) == 2)
    @test all(length(B) == 2)
end
