# Port of tests/misc/test_hermpoly.m
# (MATLAB linspace(-1,1) has 100 points, as Chebfun.linspace(-1, 1).)
using Chebfun, Test, LinearAlgebra
using Chebfun: linspace

@testset "misc/hermpoly" begin
    prefs = chebfunpref()
    tol = 1e6 * prefs.techPrefs.chebfuneps

    # Physicists' Hermite polynomials
    # needs core: horzcat ([H, x]) and column extraction (H(:,k)) in hermpoly; struct: cheb2quasi (L2 norm on an unbounded domain)
    @test_broken begin
        h0 = hermpoly(0)
        err = norm(h0 - chebfun(x -> 1 + 0 * x, [-Inf, Inf]))
        err < tol
    end

    # needs core: horzcat ([H, x]) and column extraction (H(:,k)) in hermpoly; struct: cheb2quasi (L2 norm on an unbounded domain)
    @test_broken begin
        h1 = hermpoly(1)
        err = norm(h1 - chebfun(x -> 2 * x, [-Inf, Inf]))
        err < tol
    end

    # needs core: horzcat ([H, x]) and column extraction (H(:,k)) in hermpoly; struct: cheb2quasi (L2 norm on an unbounded domain)
    @test_broken begin
        h2 = hermpoly(2)
        err = norm(h2 - chebfun(x -> 4 * x .^ 2 - 2, [-Inf, Inf]))
        err < tol
    end

    # needs core: horzcat ([H, x]) and column extraction (H(:,k)) in hermpoly
    @test_broken begin
        h3 = hermpoly(3)
        x = linspace(-1, 1)
        err = norm(feval(h3, x) - 8 * x .^ 3 + 12 * x)
        err < tol
    end

    # needs core: horzcat ([H, x]) and column extraction (H(:,k)) in hermpoly
    @test_broken begin
        h4 = hermpoly(4)
        x = linspace(-1, 1)
        err = norm(feval(h4, x) - (16 * x .^ 4 - 48 * x .^ 2 .+ 12))
        err < tol
    end

    # needs core: horzcat ([H, x]) and column extraction (H(:,k)) in hermpoly
    @test_broken begin
        h5 = hermpoly(5)
        x = linspace(-1, 1)
        err = norm(feval(h5, x) - (32 * x .^ 5 - 160 * x .^ 3 + 120 * x))
        err < 10 * tol
    end

    # needs core: horzcat ([H, x]) and column extraction (H(:,k)) in hermpoly
    @test_broken begin
        h6 = hermpoly(6)
        x = linspace(-1, 1)
        err = norm(feval(h6, x) - (64 * x .^ 6 - 480 * x .^ 4 + 720 * x .^ 2 .- 120))
        err < 100 * tol
    end

    # probabilists' Hermite polynomials:
    # needs core: horzcat ([H, x]) and column extraction (H(:,k)) in hermpoly; struct: cheb2quasi (L2 norm on an unbounded domain)
    @test_broken begin
        h0 = hermpoly(0, "prob")
        err = norm(h0 - chebfun(x -> 1 + 0 * x, [-Inf, Inf]))
        err < tol
    end

    # needs core: horzcat ([H, x]) and column extraction (H(:,k)) in hermpoly; struct: cheb2quasi (L2 norm on an unbounded domain)
    @test_broken begin
        h1 = hermpoly(1, "prob")
        err = norm(h1 - chebfun(x -> x, [-Inf, Inf]))
        err < tol
    end

    # needs core: horzcat ([H, x]) and column extraction (H(:,k)) in hermpoly; struct: cheb2quasi (L2 norm on an unbounded domain)
    @test_broken begin
        h2 = hermpoly(2, "prob")
        g2 = chebfun(x -> x .^ 2 - 1, [-Inf, Inf])
        err = norm(h2 - chebfun(x -> x .^ 2 - 1, [-Inf, Inf]))
        err < tol
    end

    # needs core: horzcat ([H, x]) and column extraction (H(:,k)) in hermpoly
    @test_broken begin
        h3 = hermpoly(3, "prob")
        x = linspace(-1, 1)
        err = norm(feval(h3, x) - (x .^ 3 - 3 * x))
        err < tol
    end

    # needs core: horzcat ([H, x]) and column extraction (H(:,k)) in hermpoly
    @test_broken begin
        h4 = hermpoly(4, "prob")
        x = linspace(-1, 1)
        err = norm(feval(h4, x) - (x .^ 4 - 6 * x .^ 2 .+ 3))
        err < tol
    end

    # (MATLAB checks 13 and 14 share err: check 14 only evaluates the norm and
    # then tests the err of check 13 against 10*tol.)
    # needs core: horzcat ([H, x]) and column extraction (H(:,k)) in hermpoly
    @test_broken begin
        h5 = hermpoly(5, "prob")
        x = linspace(-1, 1)
        err = norm(feval(h5, x) - (x .^ 5 - 10 * x .^ 3 + 15 * x))
        err < tol
    end

    # needs core: horzcat ([H, x]) and column extraction (H(:,k)) in hermpoly
    @test_broken begin
        h5 = hermpoly(5, "prob")
        x = linspace(-1, 1)
        err = norm(feval(h5, x) - (x .^ 5 - 10 * x .^ 3 + 15 * x))
        h6 = hermpoly(6, "prob")
        norm(feval(h6, x) - (x .^ 6 - 15 * x .^ 4 + 45 * x .^ 2 .- 15))
        err < 10 * tol
    end
end
