# Port of tests/chebfun2v/test_arithmetic.m
# Check the Chebfun2v constructor for simple arithmetic operations.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/arithmetic" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb2Prefs.chebfun2eps

    # These function chosen so that scl does not change.
    fh = (x, y) -> cos(x)
    f = chebfun2v(fh, fh)
    gh = (x, y) -> sin(y)
    g = chebfun2v(gh, gh)
    # exact answers.
    plus_exact = (x, y) -> cos(x) + sin(y)
    plus_exact = chebfun2v(plus_exact, plus_exact)
    minus_exact = (x, y) -> cos(x) - sin(y)
    minus_exact = chebfun2v(minus_exact, minus_exact)
    mult_exact = (x, y) -> cos(x) * sin(y)
    mult_exact = chebfun2v(mult_exact, mult_exact)

    @test norm(f + g - plus_exact) < tol
    @test norm(f - g - minus_exact) < tol
    @test norm(f .* g - mult_exact) < tol
end
