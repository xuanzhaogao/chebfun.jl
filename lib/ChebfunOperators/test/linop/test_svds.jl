# Port of tests/linop/test_svds.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "linop/svds" begin
    # Get preferences:
    pref = cheboppref()
    tol = 1e1 * pref.bvpTol

    #% Building blocks
    dom = [0, pi]
    D = operatorBlock_diff(dom)
    x = chebfun("x", dom)
    c = x .^ 2
    C = operatorBlock_mult(c)
    z = functionalBlock_zero(dom)
    E = functionalBlock_eval(dom)
    El = E(dom[1])
    Er = E(dom[end])

    #% Singular values of differential operator
    s_true = collect(5.0:-1:0)
    L = linop(D)
    U, S, V = svds(L, 6, "bvp", pref; nargout = 3)
    s = diag(S)
    @test norm(s - s_true, Inf) < maximum(s) * tol
    @test norm(L * V - U * S) < maximum(s) * tol

    #% Singular values of self adjoint operator
    s_true = collect(6.0:-1:1) .^ 2
    L = linop(D^2)
    L = addbc(L, El, 0)
    L = addbc(L, Er, 0)
    U, S, V = svds(L, 6, "bvp", pref; nargout = 3)
    s = diag(S)
    @test norm(s - s_true, Inf) < maximum(s) * tol
    @test norm(L * V - U * S) < maximum(s) * tol
end
