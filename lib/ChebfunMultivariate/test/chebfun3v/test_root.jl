# Port of tests/chebfun3v/test_root.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3v/root" begin
    # Check finding one common root of a CHEBFUN3V object.
    pref = chebfunpref()
    tol = 1e3 * pref.cheb3Prefs.chebfun3eps

    f = chebfun3((x, y, z) -> y - x^2)
    g = chebfun3((x, y, z) -> z - x^3)
    h = chebfun3((x, y, z) -> cos(exp(x * sin(-2 + y + z))))
    F = [f; g; h]
    r = root(F)

    @test length(r) == 3

    @test all(F(r[1], r[2], r[3]) .< [tol; tol; tol])
end
