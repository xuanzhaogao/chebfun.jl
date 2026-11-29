# Port of tests/chebfun/test_chebpoly.m  (@chebfun/chebpoly, deprecated)
using Chebfun, Test, LinearAlgebra, SpecialFunctions

@testset "chebfun/chebpoly" begin
    pref = chebfunpref()
    warning_off("CHEBFUN:CHEBFUN:chebpoly:deprecated")
    rev = A -> permutedims(reverse(A isa AbstractVector ? reshape(A, :, 1) : A; dims = 1))

    # Test on a smooth chebfun.
    f = chebfun(x -> cos(x))
    n = 5
    c = chebpoly(f, n)
    c_exact = [besselj(0, 1),
               0,
               -2 * besselj(2, 1),
               0,
               2 * (-23 * besselj(0, 1) + 40 * besselj(1, 1))]
    err = c - rev(c_exact)
    @test norm(err, Inf) < 1e2 * vscale(f) * eps()

    # needs struct: issing (used by horzcat)
    @test_broken begin
        g = [f f]
        c = chebpoly(g, n)
        err = c - rev([c_exact c_exact])
        norm(vec(err), Inf) < 1e2 * vscale(f) * eps()
    end

    c = chebpoly(f, n, "kind", 2)
    c_exact = [2 * besselj(1, 1),
               0,
               -6 * besselj(3, 1),
               0,
               2 * (-235 * besselj(1, 1) + 900 * besselj(2, 1))]
    err = c - rev(c_exact)
    @test norm(err, Inf) < 1e3 * vscale(f) * eps()

    # needs struct: issing (used by horzcat)
    @test_broken begin
        g = [f f]
        c = chebpoly(g, n, "kind", 2)
        err = c - rev([c_exact c_exact])
        norm(vec(err), Inf) < 1e3 * vscale(f) * eps()
    end

    # Test on a piecewise-smooth chebfun
    f = chebfun(x -> abs(x), [-1, 0, 1])
    n = 7
    c_exact = [2 / pi, 0, 4 / (3 * pi), 0, -4 / (15 * pi), 0, 4 / (35 * pi)]
    # needs arith: rdivide(::Number, ::ChebFun), sqrt, times; struct: extractColumns
    @test_broken begin
        c = chebpoly(f, n)
        norm(c - rev(c_exact), Inf) < 10 * vscale(f) * eps()
    end
    # needs struct: issing, extractColumns; arith: rdivide, sqrt, times
    @test_broken begin
        g = [f f]
        c = chebpoly(g, n)
        norm(vec(c - rev([c_exact c_exact])), Inf) < 10 * vscale(f) * eps()
    end

    c_exact = [4 / (3 * pi), 0, 4 / (5 * pi), 0, -4 / (21 * pi), 0, 4 / (45 * pi)]
    # needs struct: issing, extractColumns; arith: rdivide, sqrt, times
    @test_broken begin
        c = chebpoly(f, n, "kind", 2)
        norm(c - rev(c_exact), Inf) < 1e2 * vscale(f) * eps()
    end
    # needs struct: issing, extractColumns; arith: rdivide, sqrt, times
    @test_broken begin
        g = [f f]
        c = chebpoly(g, n, "kind", 2)
        norm(vec(c - rev([c_exact c_exact])), Inf) < 1e2 * vscale(f) * eps()
    end
    warning_on("CHEBFUN:CHEBFUN:chebpoly:deprecated")
end
