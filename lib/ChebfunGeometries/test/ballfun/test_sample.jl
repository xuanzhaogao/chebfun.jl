# Port of tests/ballfun/test_sample.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/sample" begin
    pref = chebfunpref()
    tol = 1e2 * pref.techPrefs.chebfuneps

    # Example 1
    f = ballfun((x, y, z) -> x)
    X = ChebfunCore.sample(f)
    Y = zeros(2, 3, 3)
    Y[2, :, 2] = [-1, 0.5, 0.5]
    @test norm(vec(X) - vec(Y)) < tol

    # Example 2
    f = ballfun((x, y, z) -> z)
    X = ChebfunCore.sample(f, 3, 1, 4)
    r = [0; sqrt(0.5); 1]
    cosT = [1 0.5 -0.5 -1]
    Y = reshape(r * cosT, 3, 1, 4)
    @test norm(vec(X) - vec(Y)) < tol

    # Example 3
    f = ballfun((x, y, z) -> z)
    @test norm(ballfun(ChebfunCore.sample(f, 4, 4, 4)) - f) < tol
end
