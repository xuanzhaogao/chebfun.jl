using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_techs.m
@testset "chebfun2/techs" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps
    pref.tech = ChebTech1
    F = (x, y) -> cos(x * y)
    f = chebfun2(F, [-1, 1, -1, 1], pref)
    @test norm(feval(f, 0, 0) - F(0, 0)) < tol
    pref.tech = ChebTech2
    F = (x, y) -> cos(x * y)
    f = chebfun2(F, [-1, 1, -1, 1], pref)
    @test norm(feval(f, 0, 0) - F(0, 0)) < tol
    pref.tech = TrigTech
    F = (x, y) -> cos(pi * y) * sin(pi * x)
    f = chebfun2(F, [-1, 1, -1, 1], pref)
    @test norm(feval(f, 0, 0) - F(0, 0)) < 100 * tol
end
