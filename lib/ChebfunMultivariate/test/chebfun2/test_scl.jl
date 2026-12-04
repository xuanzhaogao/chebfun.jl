using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_scl.m
@testset "chebfun2/scl" begin
    pref = chebfunpref()
    tol = 10 * pref.cheb2Prefs.chebfun2eps
    # Scale invariant
    f = chebfun2((x, y) -> cos(x * y))
    g = chebfun2((x, y) -> eps() * cos(x * y))
    err = norm(eps() * f - g)
    @test err < tol
    # hscale invariant
    f = chebfun2((x, y) -> cos(x * y))
    g = chebfun2((x, y) -> cos(x / eps() * y / eps()), eps() * [-1, 1, -1, 1])
    err = abs(f(1, 1) - g(eps(), eps()))
    @test err < tol
    err = abs(f(pi / 6, 1) - g(eps() * pi / 6, eps()))
    @test err < tol
end
