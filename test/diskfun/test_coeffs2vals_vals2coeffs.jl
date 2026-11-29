# Port of tests/diskfun/test_coeffs2vals_vals2coeffs.m
using Chebfun, Test, LinearAlgebra, Random
using Chebfun: mpower
using Chebfun: _sa_meshgrid as meshgrid
@testset "diskfun/coeffs2vals_vals2coeffs" begin
    pref = chebfunpref()
    tol = 1e2 * pref.techPrefs.chebfuneps
    # grab some coeffs
    f = diskfun((x, y) -> sin(4 * ((3 * x - 0.4)^2 + y)))
    # test 1:
    exact = coeffs2(f)
    cfs = diskfun_vals2coeffs(diskfun_coeffs2vals(exact))
    @test norm(vec(exact) - vec(cfs), Inf) < tol
    # test2: sample doubled grid and see if we get coeffs back:
    f = diskfun((x, y) -> exp(-2 * mpower(x, 3) - mpower(y - 0.4, 3)))
    c, d, r = cdr(f; nargout = 3)
    g = c * d * transpose(r)
    r = chebpts(51)
    t = trigpts(106, [-pi, pi])
    tt, rr = meshgrid(t, r)
    F = g(tt, rr)
    cfs = diskfun_vals2coeffs(F)
    @test opnorm(cfs - coeffs2(f, 106, 51), Inf) < tol
    # try the other direction:
    vals = diskfun_coeffs2vals(coeffs2(f))
    m, n = size(vals)
    t = trigpts(n, [-pi, pi])
    r = chebpts(m)
    tt, rr = meshgrid(t, r)
    @test opnorm(g(tt, rr) - vals, Inf) < 1e2 * tol
    # test low rank stuff:
    Random.seed!(7)
    f = randnfundisk(0.3)
    c, d, r = cdr(f; nargout = 3)
    c = Chebfun.get(c, "coeffs")
    r = Chebfun.get(r, "coeffs")
    u, s, v = diskfun_coeffs2vals(c, d, r)
    vals = diskfun_coeffs2vals(coeffs2(f))
    @test opnorm(vals - u * s * transpose(v), Inf) < 10 * tol
    tt = trigpts(100, [-pi, pi])
    rr = chebpts(51)
    c, d, r = cdr(f; nargout = 3)
    c = c(rr)
    r = r(tt)
    u, s, v = diskfun_vals2coeffs(c, d, r)
    F = coeffs2(f, 100, 51)
    @test opnorm(F - u * s * transpose(v), Inf) < 3 * tol
end
