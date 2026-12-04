# Port of tests/chebtech/test_extractBoundaryRoots.m
using ChebfunCore, Test, LinearAlgebra, Random
using ChebfunCore: make, techPref, feval, extractBoundaryRoots, mnorm

@testset "chebtech/extractBoundaryRoots" begin
    pref = techPref(ChebTech2)
    # Generate random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    for testclass in (ChebTech1, ChebTech2)
        # Test roots at left endpoint:
        ml = 3
        f = make(testclass, x -> sin(2 * x) * ((1 + x)^ml), nothing, pref)
        g, l, r = extractBoundaryRoots(f)
        gexact = make(testclass, x -> sin(2 * x), nothing, pref)
        err = feval(g, x) - feval(gexact, x)
        @test (mnorm(err, Inf) < (1e3^ml) * eps()) && (l[1] == ml)

        # Test roots at right endpoint:
        mr = 2
        f = make(testclass, x -> sin(cos(3 * x)) * ((1 - x)^mr), nothing, pref)
        g, l, r = extractBoundaryRoots(f)
        gexact = make(testclass, x -> sin(cos(3 * x)), nothing, pref)
        err = feval(g, x) - feval(gexact, x)
        @test (mnorm(err, Inf) < (5e2^mr) * eps()) && (r[1] == mr)

        # Test roots at both endpoints:
        ml = 1
        mr = 2
        f = make(testclass, x -> exp(x) * ((1 + x)^ml) * ((1 - x)^mr), nothing, pref)
        g, l, r = extractBoundaryRoots(f)
        gexact = make(testclass, x -> exp(x), nothing, pref)
        err = feval(g, x) - feval(gexact, x)
        @test (mnorm(err, Inf) < (1e2^(ml + mr)) * eps()) && (l[1] == ml) && (r[1] == mr)

        # Test complex case:
        ml = 1
        mr = 2
        f_op = x -> (x^2 + exp(x) + im * cos(2 * x)) * ((1 + x)^ml) * ((1 - x)^mr)
        f = make(testclass, f_op, nothing, pref)
        g, l, r = extractBoundaryRoots(f)
        gexact = make(testclass, x -> x^2 + exp(x) + im * cos(2 * x), nothing, pref)
        err = feval(g, x) - feval(gexact, x)
        @test (mnorm(err, Inf) < (2e1^(ml + mr)) * eps()) && (l[1] == ml) && (r[1] == mr)

        # Test when no roots:
        f = make(testclass, x -> sin(1 - x) / (1 - x), nothing, pref)
        g, l, r = extractBoundaryRoots(f)
        err = feval(g, x) - feval(f, x)
        @test (mnorm(err, Inf) == 0) && (l[1] == 0) && (r[1] == 0)

        # Test when roots are not explicit:
        f = make(testclass, x -> sin(1 - x), nothing, pref)
        g, l, r = extractBoundaryRoots(f)
        gexact = make(testclass, x -> sin(1 - x) / (1 - x), nothing, pref)
        err = feval(g, x) - feval(gexact, x)
        @test (mnorm(err, Inf) < 1e2 * eps()) && (r[1] == 1)

        # Test array-valued case:
        f_op = x -> [sin(x) * ((1 - x)^2), cos(x^2) * (1 + x) * (1 - x)]
        f = make(testclass, f_op, nothing, pref)
        g, l, r = extractBoundaryRoots(f)
        gexact = make(testclass, x -> [sin(x), cos(x^2)], nothing, pref)
        err = feval(g, x) - feval(gexact, x)
        @test (mnorm(err, Inf) < (1e2^2) * eps()) && all(vec(l) .== [0, 1]) &&
              all(vec(r) .== [2, 1])

        # Test on full arguments:
        ml = 1
        mr = 2
        f = make(testclass, x -> exp(x) * ((1 + x)^ml) * ((1 - x)^mr), nothing, pref)
        g = extractBoundaryRoots(f, [ml; mr])[1]
        gexact = make(testclass, x -> exp(x), nothing, pref)
        err = feval(g, x) - feval(gexact, x)
        @test mnorm(err, Inf) < (1e2^(ml + mr)) * eps()

        # Test on wrong multiplicities supplied by users:
        ml = 1
        mr = 2
        f = make(testclass, x -> exp(x) * ((1 + x)^ml) * ((1 - x)^mr), nothing, pref)
        g, l, r = extractBoundaryRoots(f, [ml + 1; mr + 2])
        gexact = make(testclass, x -> exp(x), nothing, pref)
        err = feval(g, x) - feval(gexact, x)
        @test (mnorm(err, Inf) < 1e1 * (1e1^(ml + mr)) * eps()) && (l[1] == ml) && (r[1] == mr)
    end
end
