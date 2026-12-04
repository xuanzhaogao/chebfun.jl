# Port of tests/spherefun/test_diff.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
using ChebfunCore: linspace, mexp
using ChebfunMultivariate: _sa_meshgrid as meshgrid

function _test_sph_diff_SampleError(h, g)
    m = 6
    n = m
    x = trigpts(2 * n, [-pi, pi])
    y = linspace(0, pi, m)
    L2, T2 = meshgrid(x, y)
    F = h.(L2, T2)
    approx = fevalm(g, x, y)
    return norm(vec(F) - vec(approx), Inf)
end

@testset "spherefun/diff" begin
    SampleError = _test_sph_diff_SampleError
    tol = 2e2 * chebfunpref().cheb2Prefs.chebfun2eps

    # Test derivatives of x:
    f = spherefun((lam, th) -> cos(lam) * sin(th))  # x
    fx = diff(f, 1)
    exact = (lam, th) -> 1 - (cos(lam) * sin(th))^2  # 1-x^2 or y^2 + z^2
    @test SampleError(exact, fx) < tol
    fy = diff(f, 2)
    exact = (lam, th) -> -cos(lam) * sin(th) * sin(lam) * sin(th)  # -x*y
    @test SampleError(exact, fy) < tol
    fz = diff(f, 3)
    exact = (lam, th) -> -cos(lam) * sin(th) * cos(th)  # -x*z
    @test SampleError(exact, fz) < tol

    # Test derivatives of z:
    f = spherefun((lam, th) -> cos(th))  # z
    fx = diff(f, 1)
    exact = (lam, th) -> -cos(lam) * sin(th) * cos(th)  # -x*z
    @test SampleError(exact, fx) < tol
    fy = diff(f, 2)
    exact = (lam, th) -> -sin(lam) * sin(th) * cos(th)  # -y*z
    @test SampleError(exact, fy) < tol
    fz = diff(f, 3)
    exact = (lam, th) -> 1 - cos(th)^2  # 1-z.^2  or x^2 + y^2
    @test SampleError(exact, fz) < tol

    # Shifted y:
    a = 1 / sqrt(2)
    f = spherefun((lam, th) -> sin(lam - a) * sin(th))  # Shifted y
    fx = diff(f, 1)
    exact = (lam, th) -> 0.25 * (2 * cos(lam) * cos(2 * th) * sin(lam - a) - sin(2 * lam - a) -
                                 3 * sin(a))
    @test SampleError(exact, fx) < tol
    fy = diff(f, 2)
    exact = (lam, th) -> 0.25 * (2 * sin(lam) * cos(2 * th) * sin(lam - a) + cos(2 * lam - a) +
                                 3 * cos(a))
    @test SampleError(exact, fy) < tol
    fz = diff(f, 3)
    exact = (lam, th) -> -0.5 * sin(lam - a) * sin(2 * th)
    @test SampleError(exact, fz) < tol

    # Gaussian:
    lam0 = pi / sqrt(2)
    th0 = (sqrt(5) - 2) / 2
    sig2 = 1
    r2 = (lam, th) -> 2 * (1 - (sin(th) * sin(th0)) * cos(lam - lam0) - cos(th) * cos(th0))
    f = (lam, th) -> mexp(-sig2 * r2(lam, th))
    fx = diff(spherefun(f), 1)
    exact = (lam, th) -> -0.5 * sig2 * mexp(-sig2 * r2(lam, th)) * (2 * cos(lam) *
        cos(th0) * sin(2 * th) + (cos(2 * lam - lam0) - 3 * cos(lam0) -
        2 * cos(lam) * cos(lam - lam0) * cos(2 * th)) * sin(th0))
    @test SampleError(exact, fx) < tol
end
