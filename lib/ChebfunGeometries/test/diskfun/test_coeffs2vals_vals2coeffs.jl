# Port of tests/diskfun/test_coeffs2vals_vals2coeffs.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
using ChebfunCore: mpower
using ChebfunMultivariate: _sa_meshgrid as meshgrid
include("coeffs_roundtrip_matlab_draws.jl")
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
    # Test low-rank conversions with MATLAB's rng(17) RANDNFUNDISK(0.3) draws.
    # This check exceeds the original tolerance for some draws in MATLAB.
    kx, ky = meshgrid(-8:8, -8:8)
    mask = kx .^ 2 .+ ky .^ 2 .<= 8^2
    coeffs = zeros(ComplexF64, 17, 17)
    coeffs[mask] = complex.(DISKFUN_ROUNDTRIP_REAL, DISKFUN_ROUNDTRIP_IMAG)
    coeffs ./= sqrt(count(mask))
    fsquare = real(chebfun2(coeffs, [-1.25, 1.25, -1.25, 1.25], "coeffs", "trig"))
    f = ChebfunGeometries._randnfundisk_sample(fsquare)
    c, d, r = cdr(f; nargout = 3)
    c = Base.get(c, "coeffs")
    r = Base.get(r, "coeffs")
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
