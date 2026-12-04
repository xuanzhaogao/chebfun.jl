# Port of tests/chebfun3v/test_conj.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3v/conj" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb3Prefs.chebfun3eps

    ff = (x, y, z) -> cos(x * y * z)

    f = chebfun3v(ff, ff)
    g = conj(f)
    @test norm(f - g) < tol

    f = chebfun3v(ff, ff)
    g = conj(1im * f)
    @test norm(1im * f + g) < tol

    f1 = chebfun3v(ff, ff)
    f2 = chebfun3v((x, y, z) -> sin(x + y^2), (x, y, z) -> sin(x + y^2))
    g = conj(f1 + 1im * f2)
    @test norm(f1 - 1im * f2 - g) < tol
end
