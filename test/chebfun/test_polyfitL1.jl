# Port of tests/chebfun/test_polyfitL1.m
using Chebfun, Test, LinearAlgebra

@testset "chebfun/polyfitL1" begin
    pref = chebfunpref()
    tol = 1e-8

    f = chebfun(x -> exp(x) * sin(10 * x))
    # needs linalg: chebfun_interp1 (chebfun.interp1); arith: sign, times (quasimatrix .* chebfun)
    @test_broken begin
        n = 5
        p1best = polyfitL1(f, n)
        T = chebpoly(0:n)
        err = f - p1best
        norm(sum(T .* sign(err))) < tol
    end
    # needs linalg: chebfun_interp1 (chebfun.interp1); arith: sign, times (quasimatrix .* chebfun)
    @test_broken begin
        n = 10
        p1best = polyfitL1(f, n)
        T = chebpoly(0:5)
        err = f - p1best
        norm(sum(T .* sign(err))) < tol
    end

    # General intervals:
    # needs linalg: chebfun_interp1 (chebfun.interp1); arith: sign, times (quasimatrix .* chebfun)
    @test_broken begin
        f = chebfun(x -> exp(x) * sin(10 * x), [-2, 2])
        n = 5
        p1best = polyfitL1(f, n)
        err = f - p1best
        T = chebpoly(0:n, [-2, 2])
        norm(sum(T .* sign(err))) < tol
    end

    # Check optimality in the easy case:
    # needs core: splitting; arith: abs; linalg: chebfun_interp1 (chebfun.interp1); arith: sign, times (quasimatrix .* chebfun)
    @test_broken begin
        f = chebfun(x -> abs(x), "splitting", "on")
        n = 7
        p = polyfitL1(f, n)
        err = f - p
        T = chebpoly(0:n)
        norm(sum(T .* sign(err))) < tol
    end

    # General interval, easy case:
    # needs core: splitting; arith: abs; linalg: chebfun_interp1 (chebfun.interp1); arith: sign, times (quasimatrix .* chebfun)
    @test_broken begin
        dom = [-2, 2]
        f = chebfun(x -> abs(x), dom, "splitting", "on")
        n = 7
        p = polyfitL1(f, n)
        err = f - p
        T = chebpoly(0:n, dom)
        norm(sum(T .* sign(err))) < tol
    end

    # Nonsymmetric general intervals:
    # needs linalg: chebfun_interp1 (chebfun.interp1); arith: sign, times (quasimatrix .* chebfun)
    @test_broken begin
        f = chebfun(x -> sin(x - 0.1) * cos(3 * x), [-3, 2])
        n = 11
        T = chebpoly(0:n, [-3, 2])
        p1best = polyfitL1(f, n)
        err = f - p1best
        norm(sum(T .* sign(err))) < tol
    end

    # Long domain:
    # needs linalg: chebfun_interp1 (chebfun.interp1); arith: sign, times (quasimatrix .* chebfun)
    @test_broken begin
        dom = [0, 100]
        f = chebfun(x -> sin(x - 0.1) + cos(3 * x), dom)
        n = 11
        T = chebpoly(0:n, dom)
        p1best = polyfitL1(f, n)
        err = f - p1best
        norm(sum(T .* sign(err))) < tol
    end

    # Large degree n:
    # needs linalg: chebfun_interp1 (chebfun.interp1); arith: sign, times (quasimatrix .* chebfun)
    @test_broken begin
        dom = [0, 100]
        f = chebfun(x -> sin(x - 0.1) + cos(3 * x), dom)
        n = 101
        T = chebpoly(0:n, dom)
        p1best = polyfitL1(f, n)
        err = f - p1best
        norm(sum(T .* sign(err))) < tol
    end
end
