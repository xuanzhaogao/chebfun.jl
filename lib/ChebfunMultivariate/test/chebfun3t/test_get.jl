# Port of tests/chebfun3t/test_get.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3t/get" begin
    # Test CHEBFUN3T/GET.
    pref = chebfunpref()
    tol = 1e2 * pref.cheb3Prefs.chebfun3eps

    f = chebfun3t((x, y, z) -> cos(x * y * z))
    @test norm([-1, 1, -1, 1, -1, 1] - f.domain) < tol

    @test f.vscale > 0

    @test norm(vec(f.coeffs)) > 0
end
