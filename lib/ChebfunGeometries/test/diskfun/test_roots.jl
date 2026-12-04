# Port of tests/diskfun/test_roots.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "diskfun/roots" begin
    pref = chebfunpref()
    tol = 1e5 * pref.cheb2Prefs.chebfun2eps
    # More extensive testing is needed.  Here we just test that errors aren't
    # thrown and the form of the output is reasonable.
    f = diskfun((x, y) -> x + y)
    r = roots(f)
    @test !isempty(r)
    # No zero contour exists
    f = diskfun((x, y) -> 2 + x^2)
    r = roots(f)
    @test isempty(r)
    # Zero contour at  x.^2+y.^2=.5^2
    f = diskfun((t, r) -> r^2 - 0.5^2, "polar")
    r = roots(f)
    x = chebpts(257)
    @test norm(0.5 .* exp.(1im .* x .* pi) - vec(r(x))) < tol
    # multiple roots
    f = diskfun((t, r) -> cos(5 * r), "polar")
    r = roots(f)
    rt = pi / 5 .* [1 2] .- pi / 10
    rt = rt .* exp.(1im .* x .* pi)
    r1 = r[:, 1]; r2 = r[:, 2]
    @test norm(rt[:, 1] - vec(r1(x))) < tol
    @test norm(rt[:, 2] - vec(r2(x))) < tol
    # pair of functions:
    x = diskfun((x, y) -> x)
    y = diskfun((x, y) -> y)
    f = x .^ 2 + y .^ 2 - 1 / 4
    r = roots(f, x)
    @test opnorm(r - [0 -0.5; 0 0.5]) < tol
end
