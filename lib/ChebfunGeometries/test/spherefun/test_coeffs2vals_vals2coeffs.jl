# Port of tests/spherefun/test_coeffs2vals_vals2coeffs.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
using ChebfunCore: mnorm
using ChebfunMultivariate: _sa_meshgrid as meshgrid
@testset "spherefun/coeffs2vals_vals2coeffs" begin
    pref = chebfunpref()
    tol = 1e2 * pref.techPrefs.chebfuneps
    Random.seed!(1)

    # Check that vals2coeffs and coeffs2vals are inverses:
    f = spherefun((x, y, z) -> exp(-((x - 0.4)^2 + (y - 0.9)^2 + (z - 0.1)^2)))
    exact = coeffs2(f)
    cfs = spherefun_vals2coeffs(spherefun_coeffs2vals(exact))
    @test norm(vec(exact) - vec(cfs), Inf) < tol

    # Check vals2coeffs against coeffs2:
    f = spherefun((x, y, z) -> sin(pi * x * y) + sin(pi * x * z))
    c, d, r = cdr(f; nargout = 3)
    g = c * d * transpose(r)
    lam = trigpts(50, [-pi, pi])
    th = trigpts(60, [-pi, pi])
    tt, ll = meshgrid(th, lam)
    F = g(tt, ll)
    cfs = spherefun_vals2coeffs(F)
    @test mnorm(cfs - coeffs2(f, 60, 50), Inf) < tol

    # Check coeffs2vals against evaluation:
    vals = spherefun_coeffs2vals(coeffs2(f))
    m, n = size(vals)
    th = trigpts(n, [-pi, pi])
    lam = trigpts(m, [-pi, pi])
    tt, ll = meshgrid(th, lam)
    @test mnorm(g(tt, ll) - vals, Inf) < 1e2 * tol

    # Low rank versions:
    f = randnfunsphere(0.3)
    c, d, r = cdr(f; nargout = 3)
    c = c.coeffs
    r = r.coeffs
    u, s, v = spherefun_coeffs2vals(c, d, r)
    vals = spherefun_coeffs2vals(coeffs2(f))
    @test mnorm(vals - u * s * transpose(v), Inf) < 100 * tol

    tt = trigpts(101, [-pi, pi])
    ll = trigpts(101, [-pi, pi])
    c, d, r = cdr(f; nargout = 3)
    c = c(ll)
    r = r(tt)
    u, s, v = spherefun_vals2coeffs(c, d, r)
    F = coeffs2(f, 101, 101)
    @test mnorm(F - u * s * transpose(v), Inf) < 3 * tol
end
