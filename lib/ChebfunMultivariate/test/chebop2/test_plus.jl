# Port of tests/chebop2/test_plus.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: mnorm
@testset "chebop2/plus" begin
    # Quick test for chebop2/plus.
    pref = chebfunpref()
    tol = pref.cheb2Prefs.chebfun2eps

    # Make a laplacian:
    N1 = chebop2(u -> diff(u, 2, 2))
    N2 = chebop2((x, y, u) -> diff(u, 2, 1))
    N = N1 + N2

    @test N.xorder == 2
    @test N.yorder == 2
    @test mnorm(Float64.(N.coeffs) - [0 0 1; 0 0 0; 1 0 0]) < tol   # cell2mat(N.coeffs)
end
