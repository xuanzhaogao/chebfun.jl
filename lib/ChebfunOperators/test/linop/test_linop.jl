# Port of tests/linop/test_linop.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "linop/linop" begin
    #% Building blocks
    dom = [-2, 2]
    I = operatorBlock_eye(dom)
    D = operatorBlock_diff(dom)
    x = chebfun("x", dom)

    #% Solve a linear system
    L = [D -I; I D]
    f = [x; 0 * x]
    E = functionalBlock_eval(dom)
    El = E(dom[1])
    Er = E(dom[end])
    B1 = [El -Er]
    B2 = [functionalBlock_sum(dom) El]
    L = addbc(L, B1, 0)
    L = addbc(L, B2, 1)

    #%
    types = (chebcolloc2, ultraS)
    prefs = cheboppref()
    prefs.bvpTol = 1e-13

    err = zeros(2, 4)
    for k in 1:2
        prefs.discretization = types[k]

        u = linsolve(L, f, prefs)

        # check the ODEs
        err[k, 1] = norm(diff(u[1]) - u[2] - f[1])
        err[k, 2] = norm(u[1] + diff(u[2]))

        # check the BCs
        v = u[2]; uu = u[1]
        err[k, 3] = abs(uu(-2) - v(2))
        err[k, 4] = abs(sum(uu) + v(-2) - 1)
    end

    @test all(err .< 1e-9)
end
