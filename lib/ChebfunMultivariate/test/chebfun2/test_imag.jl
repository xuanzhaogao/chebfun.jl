using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_imag.m
@testset "chebfun2/imag" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps
    f = chebfun2((x, y) -> cos(x * y))
    g = chebfun2((x, y) -> sin(x + y^2))
    # Simple consistency check:
    x = linspace(-1, 1, 3)
    xx, yy = meshgrid(x)
    h = f + im * g
    @test norm(imag(feval(h, xx, yy)) - feval(g, xx, yy)) < 10 * tol
    @test norm(imag(h) - g) < tol
end
