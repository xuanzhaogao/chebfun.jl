# Port of tests/ballfun/test_feval.m
using Chebfun, Test, LinearAlgebra
@testset "ballfun/feval" begin
    pref = chebfunpref()
    tol = 1e4 * pref.techPrefs.chebfuneps

    ## Evaluate at spherical coordinates
    # Example 1
    f = ballfun((r, lam, th) -> r * cos(lam) * sin(th), "spherical")
    F = feval(f, [0.5 0.7], [0 0], [pi/2 pi/2], "spherical")
    exact = [0.5, 0.7]
    @test norm(vec(F) - vec(exact)) < tol

    # Example 2
    f = ballfun((r, lam, th) -> r * cos(lam) * sin(th), "spherical")
    F = feval(f, [1 1], [pi/4 pi/3], [pi/2 pi/2], "spherical")
    exact = [cos(pi / 4); cos(pi / 3)]
    @test norm(vec(F) - vec(exact)) < tol

    # Example 3
    f = ballfun((r, lam, th) -> r * cos(lam) * sin(th), "spherical")
    F = feval(f, [1 1], [0 0], [pi/5 pi/7], "spherical")
    exact = zeros(1, 1, 2)
    exact[1, 1, 1] = sin(pi / 5)
    exact[1, 1, 2] = sin(pi / 7)
    @test norm(vec(F) - vec(exact)) < tol

    # Example 4
    S = [22, 23, 25]
    f = ballfun((x, y, z) -> x * y)
    r = chebpts(S[1])
    lam = pi .* trigpts(S[2])
    th = pi .* trigpts(S[3])
    exact = Chebfun.coeffs2vals(BallFun, coeffs3(f, S[1], S[2], S[3]))
    F = fevalm(f, r, lam, th)
    @test norm(vec(F) - vec(exact)) < tol

    ## Evaluate at cartesian coordinates
    # Example 5
    f = ballfun((x, y, z) -> x)
    F = f(1, 0, 0)
    @test abs(1 - F) < tol

    # Example 6
    f = ballfun((x, y, z) -> y)
    F = f(0, 0.5, 0)
    @test abs(0.5 - F) < tol

    # Example 7
    f = ballfun((x, y, z) -> z)
    F = f(0, 0, -0.3)
    @test abs(-0.3 - F) < tol

    ## EXTRACT_SPHEREFUN EXAMPLES:
    # needs spherefun: spherefun_coeffs2spherefun, spherefun (constructor), minus, norm
    # Example 8
    f = ballfun((r, lam, th) -> r * cos(lam) * sin(th), "spherical")
    @test_broken (g = f(1, :, :, "spherical"); h = spherefun((lam, th) -> cos(lam) * sin(th));
                  norm(g - h) < tol)

    # Example 9
    f = ballfun((r, lam, th) -> r * cos(th), "spherical")
    @test_broken (g = f(0.5, :, :, "spherical"); h = spherefun((lam, th) -> 0.5 * cos(th));
                  norm(g - h) < tol)

    ## COMPLEX EVALUATION
    # (MATLAB: pass(10) = abs(f(0,0,0)-1i), i.e. nonzero; the intent is that
    # the value is 1i.)
    f = ballfun((x, y, z) -> cos(x) * 1im)
    @test abs(f(0, 0, 0) - 1im) < tol
end
