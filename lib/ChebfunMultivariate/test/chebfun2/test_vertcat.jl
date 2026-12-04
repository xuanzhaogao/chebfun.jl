using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_vertcat.m
@testset "chebfun2/vertcat" begin
    pref = chebfunpref()
    tol = 10 * pref.cheb2Prefs.chebfun2eps
    f = chebfun2((x, y) -> x)
    g = chebfun2((x, y) -> y)
    F = chebfun2v((x, y) -> x, (x, y) -> y)
    @test norm(vertcat(f, g) - F) < tol
    d = [-1, 0, -2, 1]
    f = chebfun2((x, y) -> x, d)
    g = chebfun2((x, y) -> y, d)
    F = chebfun2v((x, y) -> x, (x, y) -> y, d)
    @test norm(vertcat(f, g) - F) < tol
    @test norm(vertcat(f, g) - [f; g]) < tol
    @test norm(vertcat(f) - f) < tol
end
