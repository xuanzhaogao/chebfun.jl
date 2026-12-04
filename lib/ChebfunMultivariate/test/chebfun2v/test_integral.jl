# Port of tests/chebfun2v/test_integral.m
# Test CHEBFUN2V/INTEGRAL().
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/integral" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps

    F = chebfun2v((x, y) -> -y, (x, y) -> x)
    c = chebfun(t -> exp(1im * t), [-pi, pi])
    I = integral(F, c)
    @test abs(I - 2 * pi) < tol

    F = chebfun2v((x, y) -> x * y, (x, y) -> y)
    c = chebfun(t -> exp(1im * t), [0, pi / 2])
    I = integral(F, c)
    @test abs(I - 1 / 6) < tol
end
