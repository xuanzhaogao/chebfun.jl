# Port of tests/chebop/test_svds.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/svds" begin
    pref = cheboppref()

    tol = 1e1 * pref.bvpTol

    ## SVD of differential operator
    d = [0, pi]
    N = chebop(d)
    N.op = (x, u) -> diff(u)
    U, S, V = svds(N, 10; nargout = 3)
    s = diag(S)
    s_true = collect(9.0:-1.0:0.0)
    @test norm(s - s_true, Inf) < tol * maximum(s)
    @test norm(N(V) - U * S) < tol * maximum(s)
end
