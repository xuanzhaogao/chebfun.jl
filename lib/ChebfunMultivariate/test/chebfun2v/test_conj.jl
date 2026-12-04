# Port of tests/chebfun2v/test_conj.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/conj" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps

    f = chebfun2v((x, y) -> cos(x * y), (x, y) -> cos(x * y))
    g = conj(f)
    @test norm(f - g) < tol

    f = chebfun2v((x, y) -> cos(x * y), (x, y) -> cos(x * y))
    g = conj(1im * f)
    @test norm(1im * f + g) < tol

    f1 = chebfun2v((x, y) -> cos(x * y), (x, y) -> cos(x * y))
    f2 = chebfun2v((x, y) -> sin(x + y^2), (x, y) -> sin(x + y^2))
    g = conj(f1 + 1im * f2)
    @test norm(f1 - 1im * f2 - g) < tol
end
