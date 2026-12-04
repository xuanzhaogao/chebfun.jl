# Port of tests/linop/test_eigs.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "linop/eigs" begin
    tol = 1e-7

    dom = [-pi / 2, pi / 2]
    D2 = operatorBlock_diff(dom, 2)
    E = functionalBlock_eval(dom)
    El = E(dom[1])
    Er = E(dom[end])
    L = linop(D2)
    L = addbc(L, El, 0)
    L = addbc(L, Er, 0)

    e_true = reverse(-(collect(1:6)) .^ 2)

    err = zeros(6)

    #%
    prefs = cheboppref()
    prefs.discretization = chebcolloc2
    V, D = eigs(L, 6, prefs; nargout = 2)
    e = diag(D)
    err[1] = norm(e - e_true, Inf)
    # Check that we actually computed eigenfunctions
    err[2] = norm(L * V - V * D)
    #%
    prefs.discretization = ultraS
    V, D = eigs(L, 6, 0, prefs; nargout = 2)
    e = diag(D)
    err[3] = norm(e - e_true, Inf)
    err[4] = norm(L * V - V * D)
    #%
    prefs.discretization = chebcolloc1
    V, D = eigs(L, 6, prefs; nargout = 2)
    e = diag(D)
    err[5] = norm(e - e_true, Inf)
    err[6] = norm(L * V - V * D)
    #%
    @test all(err .< tol)
end
