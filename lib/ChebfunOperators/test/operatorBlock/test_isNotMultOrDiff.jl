# Port of tests/operatorBlock/test_isNotMultOrDiff.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "operatorBlock/isNotMultOrDiff" begin
    # Construct the primitive operatorBlocks
    dom = [0, 2]
    Z, I, D, C, M = linop_primitiveOperators(dom)
    M = M(chebfun(sin, dom))

    # Check that they have the expected value of the property
    @test Z.isNotDiffOrInt == 1
    @test I.isNotDiffOrInt == 1
    @test D.isNotDiffOrInt == 0
    @test C.isNotDiffOrInt == 0
    @test M.isNotDiffOrInt == 1

    # Operations on operatorBlocks
    A = Z + I
    @test A.isNotDiffOrInt == 1
    A = Z + D
    @test A.isNotDiffOrInt == 0
    A = M * Z
    @test A.isNotDiffOrInt == 1
    A = C * Z
    @test A.isNotDiffOrInt == 1
    A = C + M
    @test A.isNotDiffOrInt == 0
    A = 2 * M
    @test A.isNotDiffOrInt == 1
    A = 2 * D
    @test A.isNotDiffOrInt == 0
end
