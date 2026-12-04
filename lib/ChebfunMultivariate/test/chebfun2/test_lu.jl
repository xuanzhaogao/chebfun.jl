using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_lu.m
@testset "chebfun2/lu" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps
    # Decomposition on [-1,1,-1,1]:
    x = chebpts(100)
    f = chebfun2((x, y) -> cos(x * y))
    L, U = lu(f; nargout = 2)
    g = L * U
    pivPos = f.pivotLocations
    # Accurate decomposition:
    @test opnorm(fevalm(f, x, x) - fevalm(g, x, x)) < tol
    @test norm(diag(L(pivPos[:, 2], :)) - ones(length(f))) < tol
    @test opnorm(tril(U(:, pivPos[:, 1]), -1)) < sqrt(tol)
    # Try the same thing on different domain:
    x = chebpts(100, [-2.1, 4.3])
    y = chebpts(100, [-1, 2.7])
    f = chebfun2((x, y) -> cos(x * y), [-2.1, 4.3, -1, 2.7])
    L, U = lu(f; nargout = 2)
    g = L * U
    pivPos = f.pivotLocations
    # Accurate decomposition:
    @test opnorm(fevalm(f, x, y) - fevalm(g, x, y)) < 2 * tol
    @test norm(diag(L(pivPos[:, 2], :)) - ones(length(f))) < tol
    @test opnorm(tril(U(:, pivPos[:, 1]), -1)) < sqrt(tol)
end
