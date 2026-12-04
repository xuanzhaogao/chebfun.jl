using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_squeeze.m
@testset "chebfun2/squeeze" begin
    pref = chebfunpref()
    tol = 10 * pref.cheb2Prefs.chebfun2eps
    # This does not squeeze:
    f = chebfun2((x, y) -> cos(x * y))
    g = squeeze(f)
    @test norm(f - g) < 2 * tol
    f = squeeze(chebfun2((x, y) -> cos(x)))
    g = chebfun(x -> cos(x))
    @test norm(f - transpose(g)) < 100 * tol
    f = squeeze(chebfun2((x, y) -> cos(y), [-1, 1, -2, 3]))
    g = chebfun(x -> cos(x), [-2, 3])
    @test norm(f - g) < tol
end
