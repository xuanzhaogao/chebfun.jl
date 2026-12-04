using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_diag.m
@testset "chebfun2/diag" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps
    # checking diag
    f = chebfun2((x, y) -> cos(x * y))
    d1 = chebfun(x -> cos(x^2))
    d2 = chebfun(x -> cos(x * (x + 0.1)), [-1, 0.9])
    @test norm(diag(f) - d1) < tol
    @test norm(diag(f, 0.1) - d2) < tol
    # Test trace:
    @test norm(sum(diag(f)) - trace(f)) < tol
    @test norm(sum(d1) - trace(f)) < tol
    # checking diag
    f = chebfun2((x, y) -> cos(x * y), [-3, 3, -1, 4])
    d1 = chebfun(x -> cos(x^2), [-1, 3])
    d2 = chebfun(x -> cos(x * (x + 0.1)), [-1.1, 3])
    @test norm(diag(f) - d1) < tol
    @test norm(diag(f, 0.1) - d2) < tol
    # Test trace:
    @test norm(sum(diag(f)) - trace(f)) < tol
    @test norm(sum(d1) - trace(f)) < tol
end
