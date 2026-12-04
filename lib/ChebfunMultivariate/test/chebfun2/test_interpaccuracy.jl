using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_interpaccuracy.m
@testset "chebfun2/interpaccuracy" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps
    # Mohsin's bugs.
    f = (x, y) -> exp(pi * (x + y))
    x = 0.995
    y = 0.99
    g = chebfun2(f)
    @test abs(f(x, y) - g(x, y)) < 3000 * tol
    # composing the same function.
    x = chebfun2((x, y) -> x)
    y = chebfun2((x, y) -> y)
    f = exp(pi * (x + y))
    x = 0.995
    y = 0.99
    @test abs(f(x, y) - g(x, y)) < 1e4 * tol
    # Nick T's function
    f = (x, y) -> exp(-100 * (x^2 - x * y + 2 * y^2 - 1 / 2)^2)
    g = chebfun2(f)
    twonorm = 0.545563608722019
    @test abs(norm(g) - twonorm) < 100 * tol
    x = 0.995
    y = 0.99
    @test abs(f(x, y) - g(x, y)) < 100 * tol
    f = chebfun2((x, y) -> exp(3 * (cos(x - 0.1) + cos(y - 0.2))))
    @test abs(f(0.1, 0.2) - exp(6)) < 1e4 * tol
end
