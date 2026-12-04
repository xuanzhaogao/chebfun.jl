# Port of tests/chebfun/test_trigcasting.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: vscale
using Chebfun1D: hscale

# Testing of various casting between TRIGFUNS and CHEBFUNS.
# NOTE: The basic operations such as CHEBFUN/PLUS, CHEBFUN/TIMES,
# CHEBFUN/RESTRICT and CHEBFUN/HORZCAT are also tested in their corresponding
# tests.
#
# (Most sections use methods owned by the arith / calculus / struct groups:
# sum, abs, quasi2cheb, times, round, floor, ceil, cumsum, diff, power, norm.
# Each is in its own nested testset.)

@testset "chebfun/trigcasting" begin
    # Get preferences:
    pref = chebfunpref()

    # We are testing here: abs, cumsum, power, round, ceil, floor,
    # quasimatrices, array-valued.
    f = chebfun(x -> cos(pi * x)^2, [1, 3], "trig")
    @testset "sum" begin
        # f{2,3}:
        @test abs(sum(subsref(f, "{}", 2, 3)) - 1 / 2) < vscale(f) * eps() * 100
    end
    @test abs(f(20) - 1) < vscale(f) * eps() * 100

    ## Test abs and quasimatrices
    f = chebfun(x -> sin(10 * x), [0, 2 * pi], "trig")
    g = chebfun(x -> x, [0, 2 * pi])
    H = [f g]
    tech = pref.tech
    @test get(H(:, 1).funs[1], "tech") == TrigTech
    @test get(H(:, 2).funs[1], "tech") == tech
    @testset "abs" begin
        AH = abs(H)
        @test get(AH(:, 1).funs[1], "tech") == tech
        @test get(AH(:, 2).funs[1], "tech") == tech

        @test norm(AH(:, 1) - abs(f), Inf) < 100 * eps() * vscale(f)
        @test norm(AH(:, 2) - abs(g), Inf) < 100 * eps() * vscale(f)
    end

    ## Test conversion to array-valued
    @testset "quasi2cheb" begin
        G = quasi2cheb(H)
        @test get(G(:, 1).funs[1], "tech") == tech
        @test get(G(:, 2).funs[1], "tech") == tech
        @test length(G(:, 1)) == length(G(:, 2))
    end

    ## Test for times
    @testset "times" begin
        f = chebfun(x -> exp(-x^2), [-10, 10], "trig")
        g = chebfun(x -> exp(-x^2), [-10, 10])
        x = chebfun(x -> x, [-10, 10])
        xx = collect(-3.0:7.0)
        fx = f .* x
        gx = g .* x
        @test norm(fx(xx) .- gx(xx), Inf) < 100 * eps() * vscale(fx)
        @test get(fx.funs[1], "tech") == tech
    end

    ## Test for round, floor, ceil
    @testset "round, floor, ceil" begin
        f = chebfun(x -> exp(sin(x)), [0, 2 * pi], "trig")
        g = chebfun(x -> exp(sin(x)), [0, 2 * pi])
        fr = round(f)
        gr = round(g)
        @test norm(domain(fr) .- domain(gr), Inf) < 100 * eps() * hscale(f)
        @test abs(sum(fr) - sum(gr)) < 100 * eps() * vscale(f)
        @test norm(floor(f) - floor(g), Inf) < 100 * eps() * vscale(f)
        @test norm(ceil(f) - ceil(g), Inf) < 100 * eps() * vscale(f)
    end

    ## Test for cumsum
    @testset "cumsum" begin
        f = chebfun(x -> sin(2 * pi * x), "trig")
        g = cumsum(f)
        h = cumsum(f + 1e-5)
        @test get(g.funs[1], "tech") == TrigTech
        @test get(h.funs[1], "tech") == tech
    end

    ## Test diff of a quasimatrix
    @testset "diff of a quasimatrix" begin
        f = chebfun(x -> sin(2 * pi * x), "trig")
        g = chebfun(x -> sin(2 * pi * x))
        H = [f g]
        @test norm(diff(H, 1, 2)) < 100 * vscale(f) * eps()
    end

    ## Test for power
    @testset "power" begin
        f = chebfun(x -> 2 + sin(pi * x), "trig")
        h = chebfun(x -> 2 + sin(pi * x))
        g = chebfun(x -> exp(x))
        @test norm(f .^ g - h .^ g, Inf) < 100 * vscale(f) * eps()
    end

    ## Test for breakpoints
    f = chebfun(x -> sin(2 * pi * x), "trig")
    g = chebfun(f, [-1, 0, 1])
    @test norm(domain(g) .- [-1, 0, 1], Inf) < 10 * eps()
end
