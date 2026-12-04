# Port of tests/chebfun3v/test_real.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3v/real" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb3Prefs.chebfun3eps

    f = chebfun3v((x, y, z) -> cos(x * y * z), (x, y, z) -> cos(x * y * z))
    g = real(f)
    @test norm(g - f) < tol

    f = chebfun3v((x, y, z) -> cos(x * y * z), (x, y, z) -> cos(x * y * z))
    g = real(1im * f)
    @test norm(g) < tol

    f1 = chebfun3v((x, y, z) -> cos(x * y * z), (x, y, z) -> cos(x * y * z))
    f2 = chebfun3v((x, y, z) -> sin(x + y^2 + z^3), (x, y, z) -> sin(x + y^2 + z^3))
    g = real(f1 + 1im * f2)
    @test norm(g - f1) < tol
end
