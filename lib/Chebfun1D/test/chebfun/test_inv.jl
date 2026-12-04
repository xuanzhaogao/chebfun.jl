# Port of tests/chebfun/test_inv.m
# This test constructs two CHEBFUN objects and uses INV() to invert them. It
# checks the inverse calculated is accurate.
# Taken from Chebfun v4 test, invtest.m, by Nick Hale  07/06/2009.
using ChebfunCore, Chebfun1D, Test, LinearAlgebra
using Chebfun1D: tweakDomain
using ChebfunCore: polyval, linspace

function _test_inv_sausagemap(s, d = 9)
    c = zeros(d + 1)
    c[d:-2:1] = [1; cumprod(collect(1:2:d-2)) ./ cumprod(collect(2:2:d-1))] ./ collect(1:2:d)
    c = c ./ sum(c)
    g = polyval(c, s)
    return g
end

@testset "chebfun/inv" begin
    pref = chebfunpref()

    algoList = ["roots", "newton", "bisection", "regulafalsi", "illinois", "brent"]

    for k in 1:6
        @testset "$(algoList[k])" begin
            x = chebfun(x -> x)
            f = sin(x)
            g = chebfun(x -> asin(x), [sin(-1), sin(1)])
            f_inv = inv(f, pref, "algorithm", algoList[k])
            tol = 100 * eps() * vscale(f_inv)
            @test norm(g - f_inv, Inf) < tol

            g = inv(f_inv, "algorithm", algoList[k])
            f, g = tweakDomain(f, g, 2e-15)
            @test norm(f - g, Inf) < tol

            x = chebfun(x -> x)
            f = chebfun(x -> _test_inv_sausagemap(x))
            f_inv = inv(f, pref, "algorithm", algoList[k])
            tol = 100 * eps() * vscale(f_inv)
            @test norm(f(f_inv) - x, Inf) + norm(f_inv(f) - x, Inf) < tol

            # Check the 'monocheck' and 'rangecheck' options.
            f = chebfun(exp)
            f_inv = inv(f, pref, "algorithm", algoList[k], "monocheck", "on",
                        "rangecheck", "on")
            tol = 100 * eps() * vscale(f_inv)
            xx = linspace(f_inv.domain[1], f_inv.domain[end], 20)
            @test norm(f(f_inv(xx)) - xx, Inf) < tol
            @test all(abs.(f_inv.domain[[1, end]] - exp.([-1, 1])) .< 10 * eps())
        end
    end

    # Check that 'monocheck' fails for a non-monotonic function.
    @test try
        f = chebfun(x -> x^2)
        f_inv = inv(f, pref, "splitting", "on", "monocheck", "on")
        false
    catch ME
        lowercase(ME.identifier) == lowercase("CHEBFUN:CHEBFUN:inv:doMonoCheck:notMonotonic")
    end

    # Test the example from the help text:
    x = chebfun(x -> x)
    f = x + 0.5 * abs(x) + 0.6 * sign(x - 0.5)
    g = inv(f)
    xx = linspace(f.domain[1], f.domain[end], 10)
    @test norm(g(f(xx)) - xx, Inf) < 10 * vscale(g) * eps()

    # Test the inverse of a decreasing function (see #1098).
    x = chebfun(x -> x)
    f = -sin(x)
    g = inv(f)
    xx = linspace(f.domain[1], f.domain[end], 10)
    @test norm(g(f(xx)) - xx, Inf) < 10 * vscale(g) * eps()
end
