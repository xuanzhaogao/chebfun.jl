# Port of tests/misc/test_lagpoly.m
# (MATLAB linspace(0,1) has 100 points, as Chebfun.linspace(0, 1).)
using Chebfun, Test, LinearAlgebra, SpecialFunctions
using Chebfun: linspace

@testset "misc/lagpoly" begin
    prefs = chebfunpref()
    tol = 1e5 * prefs.techPrefs.chebfuneps

    # Laguerre polynomials:
    # needs core: horzcat ([L, Lk]) and column extraction (L(:,k)) in lagpoly; struct: cheb2quasi (L2 norm on an unbounded domain)
    @test_broken begin
        h0 = lagpoly(0)
        norm(h0 - chebfun(x -> 1 + 0 * x, [0, Inf])) < tol
    end

    # needs core: horzcat ([L, Lk]) and column extraction (L(:,k)) in lagpoly; struct: cheb2quasi (L2 norm on an unbounded domain)
    @test_broken begin
        h1 = lagpoly(1)
        norm(h1 - chebfun(x -> -x + 1, [0, Inf])) < tol
    end

    x = linspace(0, 1)

    # needs core: horzcat ([L, Lk]) and column extraction (L(:,k)) in lagpoly
    @test_broken begin
        h2 = lagpoly(2)
        norm(feval(h2, x) - (x .^ 2 - 4 * x .+ 2) / 2) < tol
    end

    # needs core: horzcat ([L, Lk]) and column extraction (L(:,k)) in lagpoly
    @test_broken begin
        h3 = lagpoly(3)
        norm(feval(h3, x) - (-x .^ 3 + 9 * x .^ 2 - 18 * x .+ 6) / 6) < tol
    end

    # needs core: horzcat ([L, Lk]) and column extraction (L(:,k)) in lagpoly
    @test_broken begin
        h4 = lagpoly(4)
        norm(feval(h4, x) - (x .^ 4 - 16 * x .^ 3 + 72 * x .^ 2 - 96 * x .+ 24) / 24) < tol
    end

    # needs core: horzcat ([L, Lk]) and column extraction (L(:,k)) in lagpoly
    @test_broken begin
        h5 = lagpoly(5)
        norm(feval(h5, x) -
             (-x .^ 5 + 25 * x .^ 4 - 200 * x .^ 3 + 600 * x .^ 2 - 600 * x .+ 120) / 120) < 10 * tol
    end

    # needs core: horzcat ([L, Lk]) and column extraction (L(:,k)) in lagpoly
    @test_broken begin
        h6 = lagpoly(6)
        norm(feval(h6, x) -
             (x .^ 6 - 36 * x .^ 5 + 450 * x .^ 4 - 2400 * x .^ 3 + 5400 * x .^ 2 - 4320 * x .+ 720) / 720) < 100 * tol
    end

    a = 0.5
    # needs core: horzcat ([L, Lk]) and column extraction (L(:,k)) in lagpoly
    @test_broken begin
        h3a = lagpoly(3, a)
        norm(feval(h3a, x) -
             (-x .^ 3 / 6 + (a + 3) * x .^ 2 / 2 - (a + 2) * (a + 3) * x / 2 .+ (a + 1) * (a + 2) * (a + 3) / 6)) < tol
    end

    binom = (n, k) -> gamma.(n + 1) ./ (gamma.(n - k + 1) .* gamma.(k + 1))
    a = 1 / sqrt(2)
    n = 7
    L = 0
    for i in 0:n
        L = L .+ (-1)^i * binom(n + a, n - i) * x .^ i / factorial(i)
    end
    # needs core: horzcat ([L, Lk]) and column extraction (L(:,k)) in lagpoly
    @test_broken begin
        h7a = lagpoly(n, a)
        norm(feval(h7a, x) - L) < 10 * tol
    end
end
