# Port of tests/diskfunv/test_coeffs_vals.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "diskfunv/coeffs_vals" begin
    pref = chebfunpref()
    tol = 1e3 * pref.techPrefs.chebfuneps
    # grab some coeffs
    u = diskfun((x, y) -> exp(-cos(pi * (x + y))))
    v = diskfun((x, y) -> x * sin(x * y))
    f = [u; v]
    # test coeffs2:
    x, y = coeffs2(f)
    @test norm(diskfun_coeffs2diskfun(x) - u, Inf) < tol
    @test norm(diskfun_coeffs2diskfun(y) - v, Inf) < tol
    # parameters
    x, y = coeffs2(f, 50, 60)
    @test opnorm(x - coeffs2(u, 50, 60), Inf) < tol
    @test opnorm(y - coeffs2(v, 50, 60), Inf) < tol
    # test coeffs2diskfunv:
    f2 = diskfunv_coeffs2diskfunv(coeffs2(u), coeffs2(v))
    @test norm(f - f2) < tol
    # test coeffs2vals:
    x, y = coeffs2(f2)
    u, v = diskfunv_coeffs2vals(x, y)
    @test opnorm(diskfun_coeffs2vals(x) - u, Inf) < tol
    @test opnorm(diskfun_coeffs2vals(y) - v, Inf) < tol
    # test vals2coeffs:
    a, b = diskfunv_vals2coeffs(u, v)
    # (The MATLAB test stores norm(x - a, 'inf') in pass(j), which passes for
    # any nonzero value; the intent is checked.)
    @test opnorm(x - a, Inf) < tol
    @test opnorm(y - b, Inf) < tol
end
