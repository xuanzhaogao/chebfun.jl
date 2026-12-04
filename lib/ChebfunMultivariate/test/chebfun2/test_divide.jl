using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_divide.m
@testset "chebfun2/divide" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps
    f = chebfun2((x, y) -> cos(x * y))
    g = chebfun2((x, y) -> cos(x * y) / 2)
    @test norm(f ./ 2 - g) < tol
    @test norm(f / 2 - g) < tol
    @test norm(2 .\ f - g) < tol
    @test norm(2 \ f - g) < tol
end
