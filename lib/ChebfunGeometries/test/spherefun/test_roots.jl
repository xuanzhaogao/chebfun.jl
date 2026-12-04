# Port of tests/spherefun/test_roots.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
using ChebfunCore: msinh
@testset "spherefun/roots" begin
    pref = chebfunpref()
    tol = 1e5 * pref.cheb2Prefs.chebfun2eps

    # Function with a zero contour:
    f = spherefun((x, y, z) -> z)
    r = roots(f)
    @test !isempty(r)

    # Function with no zero contours:
    f = spherefun((x, y, z) -> 2 + z)
    r = roots(f)
    @test isempty(r)

    # The zero contour of z is the equator:
    f = spherefun((x, y, z) -> z)
    r = roots(f)
    @test norm(r[1][:, 3]) < tol

    f = spherefun((x, y, z) -> x)
    r = roots(f)
    @test norm(r[1][:, 1]) < tol

    f = spherefun((x, y, z) -> y)
    r = roots(f)
    @test norm(r[1][:, 2]) < tol

    # Several contours:
    f = spherefun((x, y, z) -> 2 * msinh(5 * x * y * z))
    r = roots(f)
    for j in 1:length(r)
        t = sample(r[j])
        fvals = f(t[:, 1], t[:, 2], t[:, 3])
        @test norm(fvals, Inf) < 1e-3
    end
end
