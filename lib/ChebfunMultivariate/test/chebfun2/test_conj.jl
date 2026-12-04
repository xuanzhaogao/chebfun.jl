using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_conj.m
@testset "chebfun2/conj" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps
    f = chebfun2((x, y) -> cos(x * y))
    g = conj(f)
    @test norm(f - g) < tol
    f = chebfun2((x, y) -> cos(x * y))
    g = conj(im * f)
    @test norm(im * f + g) < 100 * tol
    f1 = chebfun2((x, y) -> cos(x * y))
    f2 = chebfun2((x, y) -> sin(x + y^2))
    g = conj(f1 + im * f2)
    @test norm(f1 - im * f2 - g) < tol
end
