# Port of tests/chebop/test_uminusOp.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/uminusOp" begin
    # Test CHEBOPs where unitary minus is involved. See #2191.
    L = chebop(y -> diff(y) - 1, [0, 1])
    L.lbc = 0
    y = L \ 0
    @test y(1) == 1
    ##
    L.op = y -> -diff(y) + 1
    L.lbc = 0
    y = L \ 0
    @test y(1) == 1
    ##
    L.op = y -> -1 * diff(y) + 1
    y = L \ 0
    @test y(1) == 1

    ##
    L.op = y -> 1 - diff(y)
    y = L \ 0
    @test y(1) == 1
end
