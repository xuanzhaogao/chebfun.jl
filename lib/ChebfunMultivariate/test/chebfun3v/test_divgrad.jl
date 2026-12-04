# Port of tests/chebfun3v/test_divgrad.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3v/divgrad" begin
    pref = chebfunpref()
    tol = 50 * pref.cheb3Prefs.chebfun3eps

    # Check definition:
    F = chebfun3v((x, y, z) -> cos(x), (x, y, z) -> sin(y), (x, y, z) -> exp(z))
    divgradF = diffx(F(1), 2) + diffy(F(2), 2) + diffz(F(3), 2)
    @test norm(divgradF - divgrad(F)) < tol
end
