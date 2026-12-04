# Port of tests/chebfun3/test_biharm.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/biharm" begin
    pref = chebfunpref()
    tol = 1e6 * pref.cheb3Prefs.chebfun3eps

    # Function to be used:
    ff = (x, y, z) -> x^2 * y^2 + x^2 * z^2 + y^2 * z^2

    # Biharmonic operator applied to ff:
    f = chebfun3(ff)
    fB = biharm(f)

    # Exact solution:
    gg = (x, y, z) -> 24
    g = chebfun3(gg)

    # Compare:
    @test norm(fB - g) < tol
end
