# Port of tests/chebfun2v/test_imag.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/imag" begin
    pref = chebfunpref()
    tol = 10 * pref.cheb2Prefs.chebfun2eps

    f = chebfun2v((x, y) -> cos(x * y), (x, y) -> cos(x * y))
    g = imag(f)
    @test norm(g) < tol

    f = chebfun2v((x, y) -> cos(x * y), (x, y) -> cos(x * y))
    g = imag(1im * f)
    @test norm(f - g) < 100 * tol

    f1 = chebfun2v((x, y) -> cos(x * y), (x, y) -> cos(x * y))
    f2 = chebfun2v((x, y) -> sin(x + y^2), (x, y) -> sin(x + y^2))
    g = imag(f1 + 1im * f2)
    @test norm(f2 - g) < 100 * tol
end
