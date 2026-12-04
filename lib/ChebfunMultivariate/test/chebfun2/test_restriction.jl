using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_restriction.m
@testset "chebfun2/restriction" begin
    pref = chebfunpref()
    tol = 1e5 * pref.cheb2Prefs.chebfun2eps
    # Restricting a chebfun2 to a point.
    f = (x, y) -> exp(-10 * (x^2 + y^2))
    g = chebfun2(f)
    val = subsref(g, "{}", 0, 0, 0, 0)  # should be f(0,0);
    @test abs(val - f(0, 0)) < tol
    # Restricting to a line:
    f = (x, y) -> exp(-10 * (x^2 + y^2))
    g = chebfun2(f)
    val = subsref(g, "{}", 0, 0, -0.9, 0.1)  # should be f(0,0);
    val = val(0)
    @test abs(val - f(0, 0)) < tol
    # Restricting a chebfun2 to a chebfun.
    f = (x, y) -> exp(-10 * (x^2 + y^2))
    g = chebfun2(f)
    val = restrict(g, chebfun(t -> t + 1e-18 * im))  # should be f(x,1e-18);
    @test norm(val - chebfun(x -> f(x, 1e-18))) < tol
    # Using subrefs for restricting
    f = (x, y) -> exp(-10 * (x^2 + y^2))
    g = chebfun2(f)
    ref = MStruct(type = "()", subs = Any[pi / 6, ":"])
    val = subsref(g, ref)
    exact = chebfun(y -> f(pi / 6, y))
    @test norm(val - exact) < tol
end
