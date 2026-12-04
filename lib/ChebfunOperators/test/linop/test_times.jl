# Port of tests/linop/test_times.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "linop/times" begin
    pref = cheboppref()

    dom = [-1, 1]
    diffOp = operatorBlock_diff(dom)
    V = chebpoly(1:6)
    A = linop(diffOp)
    AV = A * V

    B = linop(2 * diffOp)
    BV = B * V

    err = norm(2 * AV - BV)
    tol = 1e-14
    @test err < tol
end
