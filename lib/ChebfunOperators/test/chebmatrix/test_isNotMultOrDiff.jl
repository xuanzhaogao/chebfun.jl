# Port of tests/chebmatrix/test_isNotMultOrDiff.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebmatrix/isNotMultOrDiff" begin
    # Construct the primitive functionalBlocks
    dom = [0, 2]
    Z, E, S, D = linop_primitiveFunctionals(dom)
    E = E(1)
    D = D(chebfun(sin, dom))

    # Throw in some operatorBlocks for good measure
    ZZ, I, DD, C, M = linop_primitiveOperators(dom)
    M = M(chebfun(sin, dom))

    # Concatenate to get chebmatrices, and check that they have the expected
    # value of the property
    A = [ZZ DD; C M]
    @test all(A.isNotDiffOrInt .== [1 0; 0 1])
    B = [I; S]
    @test all(B.isNotDiffOrInt .== [1; 0])
    C = 2 * A
    @test all(C.isNotDiffOrInt .== [1 0; 0 1])
    D = B + B
    @test all(D.isNotDiffOrInt .== [1; 0])
    E = A * A
    @test all(E.isNotDiffOrInt .== [0 0; 0 0])
end
