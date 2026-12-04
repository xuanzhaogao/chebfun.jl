# Port of tests/chebfun2v/test_jacobian.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/jacobian" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps

    # Check definition:
    F = chebfun2v((x, y) -> cos(x), (x, y) -> sin(y))
    Fx = diffx(F)
    Fy = diffy(F)
    jacF = Fx(1) .* Fy(2) - Fx(2) .* Fy(1)

    @test norm(jacF - jacobian(F)) < tol
end
