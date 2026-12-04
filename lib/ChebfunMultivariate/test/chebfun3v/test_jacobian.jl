# Port of tests/chebfun3v/test_jacobian.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3v/jacobian" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb3Prefs.chebfun3eps

    # Check definition:
    F = chebfun3v((x, y, z) -> cos(x), (x, y, z) -> sin(y), (x, y, z) -> exp(z))
    Fx = diffx(F)
    Fy = diffy(F)
    Fz = diffz(F)
    jacF = Fx(1) .* Fy(2) .* Fz(3)

    @test norm(jacF - jacobian(F)) < tol
end
