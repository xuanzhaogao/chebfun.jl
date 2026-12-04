# Port of tests/chebfun3v/test_arithmetic.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3v/arithmetic" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb3Prefs.chebfun3eps

    f = (x, y, z) -> cos(x * y * z)
    f = chebfun3v(f, f)

    g = (x, y, z) -> sin(y)
    g = chebfun3v(g, g)

    # exact answers:
    plus_exact = (x, y, z) -> cos(x * y * z) + sin(y)
    plus_exact = chebfun3v(plus_exact, plus_exact)

    minus_exact = (x, y, z) -> cos(x * y * z) - sin(y)
    minus_exact = chebfun3v(minus_exact, minus_exact)

    mult_exact = (x, y, z) -> cos(x * y * z) * sin(y)
    mult_exact = chebfun3v(mult_exact, mult_exact)

    @test norm(f + g - plus_exact) < tol

    @test norm(f - g - minus_exact) < tol

    @test norm(f .* g - mult_exact) < tol
end
