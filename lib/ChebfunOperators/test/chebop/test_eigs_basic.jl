# Port of tests/chebop/test_eigs_basic.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/eigs_basic" begin
    # NOTE: This was taken chebop_eigs in the V4 tests.
    pref = cheboppref()

    tolVals = 1e-10
    tolFuns = 1e-7
    errVals = zeros(2)
    errFuns = zeros(2)
    ## With linops
    d = domain(0, pi)
    L = -diff(d, 2)
    e = functionalBlock_eval(d)
    L = addConstraint(L, chebmatrix(e(0)))
    L = addConstraint(L, chebmatrix(e(pi)))
    pref.discretization = chebcolloc2
    V, D = eigs(L, 10, pref; nargout = 2)
    e1 = sqrt.(complex.(-diag(D)))
    errVals[1] = norm(e1 - im * collect(1:10), Inf)
    errFuns[1] = norm(L * V - V * D)
    ## With chebops
    d = [0, pi]
    N = chebop(d)
    N.op = (x, u) -> -diff(u, 2)
    N.lbc = "dirichlet"
    N.rbc = "dirichlet"
    pref.discretization = "values"
    V, D = eigs(N, 10, pref; nargout = 2)
    e2 = sqrt.(complex.(-diag(D)))
    errVals[2] = norm(e2 - im * collect(1:10), Inf)
    errFuns[2] = norm(N(V) - V * D)
    ##

    # MATLAB: pass = [(errVals < tolVals), (errFuns < tolFuns)]
    for k in 1:2
        @test errVals[k] < tolVals
    end
    for k in 1:2
        @test errFuns[k] < tolFuns
    end
end
