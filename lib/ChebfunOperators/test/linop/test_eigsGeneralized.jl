# Port of tests/linop/test_eigsGeneralized.m
# Test generalized eigenvalue problems for LINOP
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "linop/eigsGeneralized" begin
    pref = cheboppref()

    dom = [-1, 1]
    diffOp = operatorBlock_diff(dom)
    ev = functionalBlock_eval(dom)

    err = zeros(2, 6)

    #%
    # D^2*u = 1i*lam*D*u, u(-1) = u(1) = 0.
    A = linop(diffOp^2)
    A = addbc(A, ev(-1))
    A = addbc(A, ev(1))
    B = linop(1im * diffOp)

    # True eigenvalues:
    e_true = [-3, -2, -1, 1, 2, 3]

    for (j, disc) in enumerate((chebcolloc1, chebcolloc2, ultraS))
        pref.discretization = disc
        V, D = eigs(A, B, 6, 0, pref; nargout = 2)
        e = diag(D) / pi
        er = sort(real(e))
        AV = A * V
        BV = B * V
        err[1, 2j-1] = norm(er - e_true) + norm(imag(e))
        err[1, 2j] = norm(AV - BV * D)
    end

    #%
    # Now try putting the highest derivative on the right:
    # 1i*D*u = (1/lam)*D*u, u(-1) = u(1) = 0.
    A = linop(diffOp^2)
    B = linop(1im * diffOp)
    B = addbc(B, ev(-1))
    B = addbc(B, ev(1))

    # True eigenvalues:
    e_true = collect(1.0:6.0)

    for (j, disc) in enumerate((chebcolloc1, chebcolloc2, ultraS))
        pref.discretization = disc
        V, D = eigs(B, A, 6, 1, pref; nargout = 2)
        e = 1 ./ diag(D) / pi
        er = sort(real(e))
        AV = A * V
        BV = B * V
        err[2, 2j-1] = norm(er - e_true) + norm(imag(e))
        err[2, 2j] = norm(BV - AV * D)
    end

    #%
    tolVals = fill(6e-9, 2)
    tolFuns = fill(4e-7, 2)
    tol = repeat([tolVals tolFuns], 1, 3)
    @test all(err .< tol)
end
