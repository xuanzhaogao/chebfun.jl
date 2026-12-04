# Port of tests/chebfun3/test_gradient.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/gradient" begin
    pref = chebfunpref()
    tol = 1e4 * pref.cheb3Prefs.chebfun3eps

    f = chebfun3((x, y, z) -> x)
    exactGrad = chebfun3v((x, y, z) -> 1 + 0 * x, (x, y, z) -> 0 * x, (x, y, z) -> 0 * x)
    fGrad = grad(f)
    @test norm(exactGrad - fGrad) < tol

    f = chebfun3((x, y, z) -> cos(x) * exp(y) * sin(z))
    exactGrad = chebfun3v((x, y, z) -> -sin(x) * exp(y) * sin(z),
                          (x, y, z) -> cos(x) * exp(y) * sin(z), (x, y, z) -> cos(x) * exp(y) * cos(z))
    fGrad = grad(f)
    @test norm(exactGrad - fGrad) < tol

    f = chebfun3((x, y, z) -> cos(x * y * z))
    exactGrad = chebfun3v((x, y, z) -> -y * z * sin(x * y * z),
                          (x, y, z) -> -x * z * sin(x * y * z), (x, y, z) -> -x * y * sin(x * y * z))
    fGrad = grad(f)
    @test norm(exactGrad - fGrad) < tol

    f = chebfun3((x, y, z) -> x^2 + x * y^2 * z^3)
    exactGrad = chebfun3v((x, y, z) -> 2x + y^2 * z^3, (x, y, z) -> 2x * y * z^3,
                          (x, y, z) -> 3x * y^2 * z^2)
    fGrad = grad(f)
    @test norm(exactGrad - fGrad) < tol
end
