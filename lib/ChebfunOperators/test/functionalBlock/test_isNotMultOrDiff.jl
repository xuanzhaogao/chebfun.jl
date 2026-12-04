# Port of tests/functionalBlock/test_isNotMultOrDiff.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "functionalBlock/isNotMultOrDiff" begin
    # Construct the primitive functionalBlocks
    dom = [0, 2]
    Z, E, S, D = linop_primitiveFunctionals(dom)
    E = E(1)
    D = D(chebfun(sin, dom))

    # Throw in some operatorBlocks for good measure (tested later in
    # combinations with functionalBlocks)
    ZZ, I, DD, C, M = linop_primitiveOperators(dom)
    M = M(chebfun(sin, dom))

    # Check that they have the expected value of the property
    @test Z.isNotDiffOrInt == 1
    @test E.isNotDiffOrInt == 1
    @test S.isNotDiffOrInt == 0
    @test D.isNotDiffOrInt == 1

    # Operations on functionalBlocks
    A = Z + I
    @test A.isNotDiffOrInt == 1
    A = E + S
    @test A.isNotDiffOrInt == 0
    A = 2 * Z
    @test A.isNotDiffOrInt == 1
    A = 2 * S
    @test A.isNotDiffOrInt == 0
    A = S * ZZ
    @test A.isNotDiffOrInt == 1
    A = D * DD
    @test A.isNotDiffOrInt == 0
    A = E * C
    @test A.isNotDiffOrInt == 0
end
