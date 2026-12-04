# Port of tests/ballfun/test_vals2coeffs.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/vals2coeffs" begin
    pref = chebfunpref()
    tol = 1e4 * pref.techPrefs.chebfuneps

    # Example 1
    X = ones(21, 22, 23)
    V = ChebfunCore.vals2coeffs(BallFun, X)
    V2 = zeros(21, 22, 23)
    V2[1, 12, 12] = 1
    @test norm(vec(V) - vec(V2)) < tol

    # Example 2
    S = (100, 150, 200)
    m, n, p = S
    X = ones(S)
    V = ChebfunCore.vals2coeffs(BallFun, X)
    V2 = zeros(S)
    V2[1, n÷2+1, p÷2+1] = 1
    @test norm(vec(V) - vec(V2)) < tol

    # Example 3
    f = lam -> exp(1im * lam)
    lam = pi .* trigpts(3)
    vals = transpose(f.(lam))
    cfs = [0 0 1]
    @test norm(vec(ChebfunCore.vals2coeffs(BallFun, vals)) - vec(cfs)) < tol
end
