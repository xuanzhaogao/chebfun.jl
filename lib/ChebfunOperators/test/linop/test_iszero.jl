# Port of tests/linop/test_iszero.m
# Checks whether iszero information for linear chebops is being passed and
# worked with properly.
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra
using ChebfunCore: eye, mtrue

@testset "linop/iszero" begin
    d = domain(0, 1)

    I = eye(d)
    D = diff(d)
    Z = zeros(d)

    # Concatenations
    A = [I D; I Z]
    @test all(A.iszero .== [0 0; 0 1])

    # Plus
    B1 = I + Z
    @test !mtrue(B1.iszero)

    B2 = [I Z] + [I D]
    @test !any(B2.iszero .!= 0)

    B3 = [Z Z] + [Z D]
    @test all(B3.iszero .== [1 0])

    # Times
    C1 = I * [D Z]
    @test all(C1.iszero .== [0 1])

    C2 = [I; I] * Z
    @test all(C2.iszero .== [1; 1])

    # Scalars
    E1 = D * 0
    @test mtrue(E1.iszero)

    E2 = Z + 2
    @test !mtrue(E2.iszero)
end
