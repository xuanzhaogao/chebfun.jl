# Port of tests/chebmatrix/test_norm.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebmatrix/norm" begin
    pref = chebfunpref()

    # The entries of A are only CHEBFUN or DOUBLE.
    f = chebfun(x -> sin(x), [-1, -0.5, 0, 0.5, 1], pref)
    g = chebfun(x -> cos(x), [-1, -0.5, 0, 0.5, 1], pref)
    h = chebfun(x -> exp(x), [-1, -0.5, 0, 0.5, 1], pref)

    A = [f; g; h]

    chebA = chebfun(A)
    tol = 2 * eps() * vscale(chebA)

    norm2 = 2.372100421113536830
    normInf = 2.718281828459046

    @test abs(norm(A) - norm2) < tol
    @test abs(norm(A, "fro") - norm2) < tol
    @test abs(norm(A, 2) - norm2) < tol
    @test abs(norm(A, Inf) - normInf) < tol
    @test abs(norm(A, "inf") - normInf) < tol
end
