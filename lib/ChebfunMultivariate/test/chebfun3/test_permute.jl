# Port of tests/chebfun3/test_permute.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/permute" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb3Prefs.chebfun3eps
    f = chebfun3((x, y, z) -> cos(x * y * z))
    @test norm(f - permute(f, [1, 2, 3])) < tol
    @test norm(f - permute(f, [1, 3, 2])) < tol
    @test norm(f - permute(f, [2, 1, 3])) < tol
    @test norm(f - permute(f, [2, 3, 1])) < tol
    @test norm(f - permute(f, [3, 1, 2])) < tol
    @test norm(f - permute(f, [3, 2, 1])) < tol

    dom = [-3, 4, -1, 0, -pi, pi]
    f = chebfun3((x, y, z) -> cos(x) * sin(y) + 1im * z, dom)
    @test norm(f - permute(f, [1, 2, 3])) < tol
    g132 = chebfun3((x, z, y) -> cos(x) * sin(y) + 1im * z, [-3, 4, -pi, pi, -1, 0])
    @test norm(g132 - permute(f, [1, 3, 2])) < tol
    g312 = chebfun3((z, x, y) -> cos(x) * sin(y) + 1im * z, [-pi, pi, -3, 4, -1, 0])
    @test norm(g312 - permute(f, [3, 1, 2])) < tol
    g213 = chebfun3((y, x, z) -> cos(x) * sin(y) + 1im * z, [-1, 0, -3, 4, -pi, pi])
    @test norm(g213 - permute(f, [2, 1, 3])) < tol
end
