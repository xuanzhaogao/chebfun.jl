# Port of tests/chebfun/test_polyfit.m
using Chebfun, Test, LinearAlgebra, Random

@testset "chebfun/polyfit" begin
    pref = chebfunpref()
    seedRNG(7681)

    ## Test CONTINUOUSPOLYFIT on [-1 1]:
    # Check the 'nothing to do' case:
    F = chebfun(x -> x^2 + 3 * x^4, [-1, 1])
    p = polyfit(F, 5)
    @test norm(p - F) < 10 * eps() * vscale(p)

    # Check the 'nothing to do' case with breakpoints:
    F = chebfun(x -> x^2 + 3 * x^4, [-1, -0.5, 0, 0.5, 1])
    # needs core: overlap (for p - F)
    @test_broken begin
        p = polyfit(F, 6)
        norm(p - F) < 10 * eps() * vscale(p)
    end

    # Fit a quartic chebfun:
    F = chebfun(x -> x^2 + 3 * x^4, [-1, 1])
    p = polyfit(F, 4)
    @test norm(p - F) < 10 * eps() * vscale(p)

    # Fit a quartic chebfun with breakpoints:
    F = chebfun(x -> x^2 + 3 * x^4, [-1, -0.5, 0, 0.5, 1])
    # needs core: overlap (for p - F)
    @test_broken begin
        p = polyfit(F, 5)
        norm(p - F) < 10 * eps() * vscale(p)
    end

    # Fit a row quartic chebfun:
    # needs struct: transpose
    @test_broken begin
        F = transpose(chebfun(x -> x^2 + 3 * x^4, [-1, 1]))
        p = polyfit(F, 4)
        norm(p - F) < 10 * eps() * vscale(p)
    end

    # Fit a row quartic chebfun with breakpoints:
    # needs struct: transpose; core: overlap
    @test_broken begin
        F = transpose(chebfun(x -> x^2 + 3 * x^4, [-1, -0.5, 0, 0.5, 1]))
        p = polyfit(F, 4)
        norm(p - F) < 10 * eps() * vscale(p)
    end

    ## Test CONTINUOUSPOLYFIT on [0 500]:
    # Fit a quartic chebfun with breakpoint:
    # needs core: overlap (for p - F)
    @test_broken begin
        F = chebfun(x -> 3 * x^2, [0, 100, 500])
        p = polyfit(F, 2)
        norm(p - F) < 1e2 * eps() * vscale(p)
    end

    ## Test CONTINUOUSPOLYFIT for array-valued inputs:
    # needs core: overlap; struct: scalar vscale
    @test_broken begin
        F = chebfun(x -> [3 * x^3, (x^2 + 3 * x^4)], [-1, -0.5, 0, 0.5, 1])
        p = polyfit(F, 4)
        norm(p - F) < 10 * eps() * vscale(p)
    end

    ## Test trig version of polyfit:
    n = 4
    f = chebfun(x -> sin(2 * n * pi * x), [0, 1], "trig")
    p = polyfit(f, n)
    @test isPeriodicTech(p.funs[1]) && norm(p - f) < 1e2 * eps() * vscale(f)
    @test length(p) == 2 * n + 1
    p = polyfit(f, n - 1)
    @test norm(p) < 1e2 * eps() * vscale(f)

    y = chebfun(x -> cos(20 * x) + exp(cos(x)), [0, 2 * pi], "trig")
    f = polyfit(y, 20)
    # needs arith: minandmax (norm(f, Inf))
    @test_broken begin
        length(f) == length(y) && norm(f - y, Inf) < 1e-12
    end
    # needs arith: minandmax (norm(f, Inf))
    @test_broken begin
        f = polyfit(y, 19)
        g = chebfun(x -> cos(20 * x), [0, 2 * pi], "trig")
        norm(f + g - y, Inf) < 1e-12
    end

    # Test best constant fit:
    # needs core: splitting; arith: minandmax
    @test_broken begin
        y = chebfun(x -> sqrt(x + 1), "splitting", "on")
        f = polyfit(y, 0)
        norm(f - 0.942809041582063, Inf) < 10 * eps()
    end
end
