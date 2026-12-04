# Port of tests/ballfunv/test_feval.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfunv/feval" begin
    pref = chebfunpref()
    tol = 1e2 * pref.techPrefs.chebfuneps

    zero = ballfun((x, y, z) -> 0)
    r = 0.5; lam = pi; th = pi / 2

    # Example 1:
    f = ballfun((r, lam, th) -> 1, "spherical")
    F = ballfunv(f, zero, zero)
    vals = feval(F, r, lam, th, "spherical")
    vals_exact = zeros(1, 1, 1, 3)
    vals_exact[:, :, :, 1] .= 1
    @test norm(vec(vals) - vec(vals_exact), Inf) < tol

    # Example 2:
    f = ballfun((r, lam, th) -> r * sin(th) * cos(lam), "spherical")
    F = ballfunv(zero, zero, f)
    vals = feval(F, r, lam, th, "spherical")
    vals_exact = zeros(1, 1, 1, 3)
    vals_exact[:, :, :, 3] .= -0.5
    @test norm(vec(vals) - vec(vals_exact), Inf) < tol
end
