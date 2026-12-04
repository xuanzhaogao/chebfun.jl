# Port of tests/chebfun3/test_scl.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/scl" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb3Prefs.chebfun3eps

    # Check scale invariance in function values:
    f = chebfun3((x, y, z) -> cos(x * y * z))
    g = chebfun3((x, y, z) -> eps() * cos(x * y * z))
    err = norm(eps() * f - g)
    @test err < tol

    # Check scale invariance in the domain:
    g = chebfun3((x, y, z) -> cos(x / eps() * y / eps() * z / eps()), eps() * [-1, 1, -1, 1, -1, 1])
    err = abs(f(1, 1, 1) - g(eps(), eps(), eps()))
    @test err < tol
    err = abs(f(pi / 6, 1, 1) - g(eps() * pi / 6, eps(), eps()))
    @test err < tol
end
