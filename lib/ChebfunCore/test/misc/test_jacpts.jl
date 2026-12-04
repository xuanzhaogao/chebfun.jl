# Port of tests/misc/test_jacpts.m
# (MATLAB's row vector of weights w is a Julia Vector; w*x -> w'*x.)
using ChebfunCore, Test, LinearAlgebra
using SpecialFunctions: beta

@testset "misc/jacpts" begin
    # Choose a tolerance:
    tol = 1e-12

    # Test a small n (using REC)
    n = 42
    a = -0.1
    b = 0.3
    x = jacpts(n, a, b)
    @test size(x) == (n,)
    x, w, v = jacpts(n, a, b; nargout = 3)
    @test size(x) == (n,) && size(w) == (n,) && size(v) == (n,)
    @test abs(w' * x - 0.363593965943934) < tol && abs(w' * x .^ 2 - 0.670376374709129) < tol
    @test abs(x[37] - 0.912883347814032) < tol
    @test abs(w[37] - 0.046661910947553) < tol
    @test abs(v[37] - 0.320696510075909) < tol

    # Test on [0, 10]:
    x, w, v = jacpts(n, a, b, [0, 10]; nargout = 3)
    @test abs(w' * x - 81.519974175437831) < 10 * tol && abs(w' * x .^ 2 - 585.9248143859594) < 100 * tol
    @test abs(x[38] - 9.702339316456870) < tol
    @test abs(w[38] - 0.279566831611687) < tol
    @test abs(v[38] + 0.248832970298009) < tol

    # Test a larger n (using ASY)
    a = -0.7
    b = 1.3
    n = 251
    x = jacpts(n, a, b)
    @test size(x) == (n,)
    x, w, v = jacpts(n, a, b; nargout = 3)
    @test size(x) == (n,) && size(w) == (n,) && size(v) == (n,)
    @test abs(w' * x - 5.693053859952719) < 2 * tol && abs(w' * x .^ 2 - 5.218632704956658) < 2 * tol
    @test abs(x[37] + 0.893103435898983) < tol
    @test abs(w[37] - 1.962534523788093e-04) < tol
    @test abs(v[37] - 0.042040484981163) < tol

    # Test on [0, 10]:
    x, w, v = jacpts(n, a, b, [0, 10]; nargout = 3)
    @test abs(w' * x - 859.7954446702054) < 200 * tol && abs(w' * x .^ 2 - 7881.458242810217) < 2000 * tol
    @test abs(x[38] - 0.562894092705871) < tol
    @test abs(w[38] - 0.002830847963541) < tol
    @test abs(v[38] + 0.045147639085330) < tol

    # Test n = 1:
    a = 1
    b = 2
    x, w = jacpts(1, a, b; nargout = 2)
    @test abs(x[1] - (b - a) / (a + b + 2)) < tol
    @test abs(w[1] - 2^(a + b + 1) * beta(a + 1, b + 1)) < tol

    # See #1634
    x1, w1 = jacpts(200000, 0.2, 0.2; nargout = 2)
    @test abs(sum(w1' * x1)) < 10 * eps()

    # See #1707
    # [~, w] = jacpts(1e6, -.5, 0);  (This takes too long; skipped in MATLAB.)

    _, w = jacpts(114, -0.5, 0; nargout = 2)
    @test sum(w) - 2 * sqrt(2) < 10 * eps()

    x, w = jacpts(100000, 1, 1; nargout = 2)
    @test sum(w) - 4 / 3 < 100 * eps()
    @test w' * x .^ 2 - 4 / 15 < 10 * eps()

    # Fix a scaling bug when using GW
    x, w = jacpts(25, 0.3, 0.5, "GW"; nargout = 2)
    @test abs(sum(w) - 1.652030414885670) < 100 * eps()

    # Fix a problem with sign errors for certain a, b, n choices in asy formula:
    a = 0.1785
    b = 2
    x1a, w1a = jacpts(100, a, b, [-1, 1], "asy"; nargout = 2)
    x1r, w1r = jacpts(100, a, b, [-1, 1], "rec"; nargout = 2)
    @test norm(x1a - x1r) < 100 * eps() && norm(w1a - w1r) < 100 * eps()

    # Test jacpts with n = 1:
    a = 0.14
    b = 1.1
    interval = [-2, 3]
    w_true = 14.285331512144
    x, w = jacpts(1, a, b, interval; nargout = 2)
    @test norm(w .- w_true) < 1e-12

    # Test jacpts with n = 1:
    a = 2
    b = 2
    interval = [-2, 3]
    w_true = 625 / 6
    x, w = jacpts(1, a, b, interval; nargout = 2)
    @test norm(w .- w_true) < 1e-13
end
