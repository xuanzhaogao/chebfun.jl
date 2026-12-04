# Port of tests/linop/test_operarith.m
# This test checks basic arithmetic operations of linops.
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "linop/operarith" begin
    d = [-1, 4]
    Z, I, D, C, M = linop_primitiveOperators(d)
    f = chebfun(x -> exp(sin(x)^2 + 2), d)

    #%
    F = M(f)
    A = -(2 * D^2 - F * C + 3 * I)
    Af = A * f

    #%
    @test norm(Af - (f .* cumsum(f) - 2 * diff(f, 2) - 3 * f)) < 1e4 * eps()
end
