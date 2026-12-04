# Port of tests/linop/test_concatenation.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "linop/concatenation" begin
    # TODO: Tests assume a chebcolloc2 discretization.
    I = operatorBlock_eye([0, 2])
    D = operatorBlock_diff([0, 1, 2])
    x = chebfun("x", [0, 2])
    X = operatorBlock_mult(x)

    pref = cheboppref()
    pref.discretization = chebcolloc2

    #%
    A = I + 2 * X
    B = D^2

    C = [A A]
    C5 = matrix(C, 5, pref)
    @test all(size(C5) .== (5, 10))

    C = [A; A]
    C5 = matrix(C, 5, pref)
    @test all(size(C5) .== (10, 5))

    #%
    C = [A B]
    C5 = matrix(C, [5, 5], pref)
    @test all(size(C5) .== (10, 20))

    C = [A; B]
    C5 = matrix(C, [5, 5], pref)
    @test all(size(C5) .== (20, 10))

    #%
    C = [A B]
    E = [C; 2 * C]
    C5 = matrix(C, [5, 5], pref)
    @test all(size(C5) .== (10, 20))

    C = [A x]
    C5 = matrix(C, 5, pref)
    @test all(size(C5) .== (5, 6))

    E = [C; C]
    C5 = matrix(C, 5, pref)
    @test all(size(C5) .== (5, 6))

    #%
    x = chebfun("x", [0, 0.5, 2])
    C5 = matrix([x D], [5, 5, 5], pref)
    @test all(size(C5) .== (15, 16))
end
