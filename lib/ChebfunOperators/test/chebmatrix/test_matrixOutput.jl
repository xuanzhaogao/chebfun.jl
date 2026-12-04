# Port of tests/chebmatrix/test_matrixOutput.m
# Chebmatrix operations resulting only in doubles should return a normal
# matrix.
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebmatrix/matrixOutput" begin
    dom = [-3, 1]
    # A chebmatrix with 5 column functions
    T = chebpoly(1:5, dom)
    T = chebmatrix(T)
    C = T' * T
    @test C isa AbstractArray{<:Number} && all(size(C) .== (5, 5))

    # Two rows, 5 columns
    TT = [T; T]
    CC = TT' * TT
    @test CC isa AbstractArray{<:Number} && all(size(CC) .== (5, 5))

    # Operators involved, output should not be numeric
    Z, I, D, C, M = linop_primitiveOperators(dom)
    A = [I D; Z C]
    f = [chebpoly(1, dom); chebpoly(5, dom)]
    Af = A * f
    @test Af isa ChebMatrix && all(b -> b isa ChebFun, Af.blocks) && all(size(Af) .== (2, 1))

    # Functionals involved, output should be numeric
    Z, E, S, D = linop_primitiveFunctionals(dom)
    J = [Z - E(1) S]
    Jf = J * f
    @test Jf isa AbstractArray{<:Number} && all(size(Jf) .== (1, 1))
    K = [J' J']
    Kf = K * f
    @test Kf isa AbstractArray{<:Number} && all(size(Kf) .== (2, 1))
end
