# Port of tests/chebfun3/test_conj.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/conj" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb3Prefs.chebfun3eps

    # Test whether the conjugate of a real-valued CHEBFUN3 is itself.
    f = chebfun3((x, y, z) -> cos(x * y * z))
    h = conj(f)
    @test norm(f - h) < tol

    # Test whether the conjugate of 1i*f is -1i*f.
    h = conj(1im * f)
    @test norm(1im * f + h) < 100 * tol

    # Test whether the conjugate of f+1i*g is f-1i*g.
    g = chebfun3((x, y, z) -> sin(x + y^2 + z^3))
    h = conj(f + 1im * g)
    @test norm(f - 1im * g - h) < tol
end
