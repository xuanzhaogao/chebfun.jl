using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_abs.m
@testset "chebfun2/abs" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps
    f = chebfun2((x, y) -> cos(x * y) + 2)
    @test norm(f - abs(f)) < tol
    @test norm(f - abs(-f)) < tol
    f = chebfun2((x, y) -> cos(x * y) + 2, [-3, 4, -1, 10])
    @test norm(f - abs(f)) < tol
    @test norm(f - abs(-f)) < tol
end
