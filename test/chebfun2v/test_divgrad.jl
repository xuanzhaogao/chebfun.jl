# Port of tests/chebfun2v/test_divgrad.m
using Chebfun, Test, LinearAlgebra, Random

@testset "chebfun2v/divgrad" begin
    pref = chebfunpref()
    tol = 50 * pref.cheb2Prefs.chebfun2eps

    # Check definition:
    F = chebfun2v((x, y) -> cos(x), (x, y) -> sin(y))
    divgradF = diffx(F(1), 2) + diffy(F(2), 2)
    @test norm(divgradF - divgrad(F)) < tol
end
