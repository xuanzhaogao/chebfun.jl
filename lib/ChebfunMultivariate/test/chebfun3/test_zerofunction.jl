# Port of tests/chebfun3/test_zerofunction.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/zerofunction" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb3Prefs.chebfun3eps

    # Different ways to make the zero function:
    f = chebfun3(0)
    f = chebfun3((x, y, z) -> 0 * x)
    f = chebfun3(0, [-2, 2, -3, 3, -4, 4])
    f = chebfun3(0)

    g = chebfun3((x, y, z) -> cos(x * y * z))
    @test abs(norm(g + f) - norm(g)) < tol

    v = abs(f(pi / 6, pi / 6, pi / 6))
    v = v + rank(f)
    @test v == 0

    @test abs(norm(sum(f))) == 0
    v = abs(sum3(f))
    v = v + abs(norm(diff(f)))
    v = v + abs(norm(diff(f, 1, 1)))
    @test v == 0

    r = rand(10, 8)
    v = f(r, r, r)
    @test all(size(v) .== size(r))
end
