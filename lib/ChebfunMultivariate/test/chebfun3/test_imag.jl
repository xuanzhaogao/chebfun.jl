# Port of tests/chebfun3/test_imag.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/imag" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb3Prefs.chebfun3eps
    f = chebfun3((x, y, z) -> cos(x * y * z))
    g = chebfun3((x, y, z) -> sin(x + y^2 + z^3))
    x = ChebfunCore.linspace(-1, 1, 3)
    xx = [x[i] for i in 1:3, j in 1:3, k in 1:3]
    yy = [x[j] for i in 1:3, j in 1:3, k in 1:3]
    zz = [x[k] for i in 1:3, j in 1:3, k in 1:3]
    h = f + 1im * g
    fVals = feval(h, xx, yy, zz)
    gVals = feval(g, xx, yy, zz)
    @test norm(imag(vec(fVals)) - vec(gVals)) < tol
    @test norm(imag(h) - g) < tol
end
