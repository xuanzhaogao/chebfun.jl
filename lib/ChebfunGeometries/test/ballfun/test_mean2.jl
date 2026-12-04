# Port of tests/ballfun/test_mean2.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/mean2" begin
    pref = chebfunpref()
    tol = 1e4 * pref.techPrefs.chebfuneps

    # Example 1:
    f = ballfun((x, y, z) -> 1)
    I = mean2(f, [1, 2])
    g = chebfun(x -> 1, [-pi, pi], "trig")
    @test norm(I - g) < tol

    # Example 2:
    f = ballfun((x, y, z) -> 2)
    I = mean2(f, [2, 3])
    g = chebfun(x -> 2)
    @test norm(I - g) < tol

    # Example 3:
    f = ballfun((x, y, z) -> 3)
    I = mean2(f, [1, 3])
    g = chebfun(x -> 3, [-pi, pi], "trig")
    @test norm(I - g) < tol
end
