# Port of tests/linop/test_eigsGeneralizedSys.m
# Test generalized eigenvalue problems for LINOP systems
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "linop/eigsGeneralizedSys" begin
    pref = cheboppref()

    dom = [-1, 1]
    diffOp = operatorBlock_diff(dom)
    I = operatorBlock_eye(dom)
    Z = operatorBlock_zeros(dom)
    ev = functionalBlock_eval(dom)
    z = functionalBlock_zero(dom)

    A = [diffOp^2 diffOp; diffOp diffOp^2]
    B = [I diffOp; diffOp I]
    A = linop(A)
    A = addbc(A, [ev(-1) z])
    A = addbc(A, [ev(1) z])
    A = addbc(A, [z ev(-1)])
    A = addbc(A, [z ev(1)])
    B = linop(B)
    e_true = -1 .+ 1im * pi * [-1, 1, -1, 1, -2, 2, -2, 2, -3, 3, -3, 3]

    err = zeros(1, 6)
    for (j, disc) in enumerate((chebcolloc1, chebcolloc2, ultraS))
        pref.discretization = disc
        V, D = eigs(A, B, 12, 0, pref; nargout = 2)
        e = diag(D)
        AV = A * V
        BV = B * V
        err[1, 2j-1] = norm(e - e_true)
        err[1, 2j] = norm(AV - BV * D)
    end

    #%
    tolVals = 6e-9
    tolFuns = 4e-7
    tol = repeat([tolVals tolFuns], 1, 3)
    @test all(err .< 10 * tol)
end
