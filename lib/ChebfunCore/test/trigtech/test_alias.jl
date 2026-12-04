# Port of tests/trigtech/test_alias.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, alias, vals2coeffs, evalop, mnorm

@testset "trigtech/alias" begin
    # Set a tolerance (pref.chebfuneps doesn't matter)
    tol = 10 * eps()

    function test_alias_by_interpolating(op, n, tol)
        f = make(TrigTech, op)
        c = alias(TrigTech, f.coeffs, n)
        x = trigpts(TrigTech, size(c, 1))
        cexact = vals2coeffs(TrigTech, evalop(op, x))
        return mnorm(c - cexact, Inf) < tol
    end

    # Test padding of a vector of coefficients.
    c0 = collect(1.0:9.0)
    c1 = alias(TrigTech, c0, 13)
    @test norm([0; 0; c0; 0; 0] - vec(c1), Inf) == 0

    # Compare against result of evaluating on a smaller grid:
    for n in [1, 2, 3, 7, 10, 12, 15]
        @test test_alias_by_interpolating(x -> cos(1 + sin(2 * pi * x)), n, tol)
    end

    # Complex function:
    for n in [1, 2, 3, 7, 10, 12, 15]
        @test test_alias_by_interpolating(x -> cos(1 + sin(pi * x)) + im * exp(cos(pi * x)), n, tol)
    end

    # Larger grid:
    for n in [8, 15]
        @test test_alias_by_interpolating(x -> 1 + cos(3 * pi * x), n, tol)
    end

    # Complex function:
    for n in [8, 15]
        @test test_alias_by_interpolating(x -> 1 + cos(3 * pi * x) + im * sin(2 * pi * x), n, tol)
    end

    # Array-valued function:
    for n in [1, 2, 3, 7, 10, 12, 15]
        @test test_alias_by_interpolating(x -> [cos(pi * x), sin(1 + cos(pi * x)), exp(cos(pi * x))], n, tol)
    end
end
