# Port of tests/chebfun3/test_vertcat.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/vertcat" begin
    pref = chebfunpref()
    tol = 10 * pref.cheb3Prefs.chebfun3eps
    f = chebfun3((x, y, z) -> x)
    g = chebfun3((x, y, z) -> y)
    h = chebfun3((x, y, z) -> z)
    F = chebfun3v((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z)
    @test norm(vertcat(f, g, h) - F) < tol

    dom = [-1, 0, -2, 1, 2, 4]
    f = chebfun3((x, y, z) -> x, dom)
    g = chebfun3((x, y, z) -> y, dom)
    h = chebfun3((x, y, z) -> z, dom)
    F = chebfun3v((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z, dom)
    @test norm(vertcat(f, g, h) - F) < tol
    @test norm(vertcat(f, g, h) - [f; g; h]) < tol
    @test norm(vertcat(f) - f) < tol
end
