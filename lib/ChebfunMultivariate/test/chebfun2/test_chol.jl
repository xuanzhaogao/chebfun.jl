using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_chol.m
@testset "chebfun2/chol" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps
    # Decomposition on [-1,1,-1,1]:
    x = chebpts(100)
    f = chebfun2((x, y) -> 1 / (10 + x^2 + y^2))
    R = chol(f)
    g = R' * R
    pivPos = f.pivotLocations
    # Accurate decomposition:
    @test norm(pivPos[:, 1] - pivPos[:, 2]) < tol
    @test opnorm(fevalm(f, x, x) - fevalm(g, x, x)) < tol
    @test norm(R(1, pivPos[1, 2]) - sqrt(feval(f, pivPos[1, 1], pivPos[1, 2]))) < tol
    p = pivPos[:, 1]
    @test norm(diag(R(:, p)' * R(:, p)) - f(p, p)) < tol
    # Try the same thing on different domain:
    x = chebpts(100, [-2.1, 4.3])
    f = chebfun2((x, y) -> 1 / (10 + x^2 + y^2), [-2.1, 4.3, -2.1, 4.3])
    R = chol(f)
    g = R' * R
    pivPos = f.pivotLocations
    # Accurate decomposition:
    @test norm(pivPos[:, 1] - pivPos[:, 2]) < tol
    @test opnorm(fevalm(f, x, x) - fevalm(g, x, x)) < tol
    @test norm(R(1, pivPos[1, 2]) - sqrt(feval(f, pivPos[1, 1], pivPos[1, 2]))) < tol
    p = pivPos[:, 1]
    @test norm(diag(R(:, p)' * R(:, p)) - f(p, p)) < tol
    # Example from #1331.
    x = chebfun(x -> x)
    A = [x .^ 2 x .^ 4]
    B = A * A'
    R = chol(B)
    err = norm(transpose(R) * R - B, Inf)
    @test err < tol
end
