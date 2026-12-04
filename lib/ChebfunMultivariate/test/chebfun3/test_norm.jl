# Port of tests/chebfun3/test_norm.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/norm" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb3Prefs.chebfun3eps

    f = chebfun3((x, y, z) -> x)
    exact = 2 * sqrt(2 / 3)      # sqrt(sum3(x.^2))
    @test abs(norm(f) - exact) < tol
    exact = 1
    @test abs(norm(f, "inf") - exact) < tol
    exact = (8 / 5)^(1 / 4)
    @test abs(norm(f, 4) - exact) < tol

    f = chebfun3((x, y, z) -> 1im * x)
    exact = 2 * sqrt(2 / 3)      # sqrt(sum3(x.^2))
    @test abs(norm(f) - exact) < tol
    exact = 1
    # The MATLAB test uses thistol = 0.004 when the Optimization Toolbox is
    # not installed (minandmax3 then uses fminsearch); the Julia port always
    # uses the fminsearch branch of minandmax3.
    thistol = 0.004
    @test abs(norm(f, "inf") - exact) < thistol
    exact = (8 / 5)^(1 / 4)
    @test abs(norm(f, 4) - exact) < tol
end
