# Port of tests/chebfun3/test_minus.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/minus" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb3Prefs.chebfun3eps
    ff = (x, y, z) -> cos(x * y * z)
    gg = (x, y, z) -> x + y + z + x * y * z
    f = chebfun3(ff)
    g = chebfun3(gg)
    FminusG = chebfun3((x, y, z) -> ff(x, y, z) - gg(x, y, z))
    @test norm((f - g) - FminusG) < tol

    dom = [-1, pi, 0, 2pi, -pi, pi]
    f = chebfun3(ff, dom)
    g = chebfun3(gg, dom)
    FminusG = chebfun3((x, y, z) -> ff(x, y, z) - gg(x, y, z), dom)
    @test norm((f - g) - FminusG) < tol

    # [x, ~, ~] = cheb.xyz:
    x = chebfun3((x, y, z) -> x)
    f = x
    g = 0.9999999 * x
    @test norm(f - g) > 0
end
