# Port of tests/chebfun3v/test_imag.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3v/imag" begin
    pref = chebfunpref()
    tol = 10 * pref.cheb3Prefs.chebfun3eps

    f = chebfun3v((x, y, z) -> cos(x * y * z), (x, y, z) -> sin(x * y * z),
                  (x, y, z) -> exp(x * y * z))
    g = imag(f)
    @test norm(g) < tol

    f = chebfun3v((x, y, z) -> cos(x * y * z), (x, y, z) -> sin(x * y * z),
                  (x, y, z) -> exp(x * y * z))
    g = imag(1im * f)
    @test norm(f - g) < 100 * tol

    f1 = chebfun3v((x, y, z) -> cos(x * y * z), (x, y, z) -> sin(x * y * z),
                   (x, y, z) -> exp(x * y * z))
    f2 = chebfun3v((x, y, z) -> sin(x + y^2 + z), (x, y, z) -> sin(x + y^2 + z),
                   (x, y, z) -> exp(x * y * z))
    g = imag(f1 + 1im * f2)
    @test norm(f2 - g) < 100 * tol
end
