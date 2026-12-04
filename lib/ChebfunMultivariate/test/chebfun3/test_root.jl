# Port of tests/chebfun3/test_root.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/root" begin
    pref = chebfunpref()
    tol = 10 * pref.cheb3Prefs.chebfun3eps

    f = chebfun3((x, y, z) -> y - x^2)
    g = chebfun3((x, y, z) -> z - x^3)
    h = chebfun3((x, y, z) -> cos(exp(x * sin(-2 + y + z))))
    r = root(f, g, h)
    @test f(r[1], r[2], r[3]) < tol
    @test g(r[1], r[2], r[3]) < tol
    @test h(r[1], r[2], r[3]) < tol

    tol = 1e-2
    f = chebfun3((x, y, z) -> x^2 - tol)
    g = chebfun3((x, y, z) -> y^2 - tol)
    h = chebfun3((x, y, z) -> z^2 - tol)
    r = root(f, g, h)
    @test f(r[1], r[2], r[3]) < tol
    @test g(r[1], r[2], r[3]) < tol
    @test h(r[1], r[2], r[3]) < tol
end
