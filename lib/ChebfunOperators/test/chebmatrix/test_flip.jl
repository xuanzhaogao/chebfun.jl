# Port of tests/chebmatrix/test_flip.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebmatrix/flip" begin
    pref = chebfunpref()

    d = [-2, 2]
    x = chebfun("x", d)
    a11 = sign(x)
    a12 = cos(pi * x) + 1im * sin(x)
    a13 = operatorBlock_mult(x .^ 2)
    a21 = pi
    a22 = 2 * pi
    a23 = functionalBlock_sum(d)
    a31 = atan(x)
    a32 = abs(a11)
    a33 = operatorBlock_diff(d)

    A = [a11 a12 a13; a21 a22 a23; a31 a32 a33]
    B = flipud(A)

    for j in 1:3
        @test isequal(A[1, j], B[3, j])
    end
    for j in 1:3
        @test isequal(A[2, j], B[2, j])
    end

    B = fliplr(A)

    for j in 1:3
        @test isequal(A[j, 1], B[j, 3])
    end
    for j in 1:3
        @test isequal(A[j, 2], B[j, 2])
    end
end
