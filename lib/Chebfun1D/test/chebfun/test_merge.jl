# Port of tests/chebfun/test_merge.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: vscale, linspace

@testset "chebfun/merge" begin
    pref = chebfunpref()

    seedRNG(6178)

    # Test something easy (the example from docs):
    pref2 = chebfunpref(pref)
    pref2.splitting = true
    f = chebfun(x -> x^2, [-1, 0, 1], pref2)
    g = merge(f)
    @test length(g.funs) == 1
    xx = linspace(-1, 1, 100)
    @test norm(feval(f, xx) - feval(g, xx), Inf) < 10 * eps()

    # Test selective merge on many points:
    pref2 = chebfunpref(pref)
    pref2.splitting = true
    f = chebfun(x -> sin(10 * pi * x), collect(-1:0.5:2), pref2)
    g, mergedPts = merge(f, [2; 4:6]; nargout = 2)
    @test length(g.funs) == 2
    xx = linspace(-1, 2, 100)
    err = norm(feval(f, xx) - feval(g, xx), Inf)
    tol = 1e2 * eps()
    @test err < tol
    @test all(mergedPts .== [2; 4:6])

    # Test a non-smooth function:
    h = chebfun(x -> sin(x) + abs(x - 0.5), [-1, 0, 1], "splitting", "on")
    p, mergedPts = merge(h; nargout = 2)
    @test length(p.funs) == 2 && norm(p.domain - [-1, 0.5, 1], Inf) < 10 * eps()
    @test norm(feval(h, xx) - feval(p, xx), Inf) < 10 * eps()
    @test all(mergedPts .== 2)

    # Test an array-valued CHEBFUN:
    f = chebfun(x -> [x, x^2], [-1, -0.1, -0.1 + eps(), 0, 1])
    g = merge(f)
    @test length(g.domain) == 2 && all(g.domain .== [-1, 1])

    # Test row CHEBFUNs:
    f = chebfun(x -> x, [-1, 0, 1])
    g = merge(transpose(f))
    @test isequal(g.domain, [-1.0, 1.0]) && g.isTransposed
    f = chebfun(x -> abs(x), [-1, 0, 1])
    g = merge(transpose(f))
    @test isequal(g.domain, [-1.0, 0.0, 1.0]) && g.isTransposed

    #% Test for singular function:

    # Set the domain:
    dom = [-2, 7]

    pow1 = -1
    pow2 = -1
    op = x -> (x - dom[1])^pow1 * sin(10 * x) * (x - dom[2])^pow2
    pref = chebfunpref()
    f = chebfun(op, dom, "exps", [-1, -1])
    @testset "addBreaksAtRoots" begin   # (uses roots of the calculus group)
        g = addBreaksAtRoots(f)
        h = merge(g)

        # Checking domain:
        domCheck = [dom[1] + 0.1, dom[2] - 0.1]

        # Generate a few random points to use as test values:
        x = Base.diff(domCheck)[1] .* rand(100) .+ domCheck[1]

        vals_h = feval(h, x)
        vals_exact = op.(x)
        err = vals_h - vals_exact
        @test norm(err, Inf) < 2e4 * get(h, "vscale") * eps()
    end

    #% Test for function defined on unbounded domain:
    dom = [collect(0:10:100); Inf]
    domCheck = [0, 100]

    # Generate a few random points to use as test values:
    x = Base.diff(domCheck)[1] .* rand(100) .+ domCheck[1]

    # (MATLAB's sin(Inf) is NaN; Julia's throws a DomainError.)
    msin(x) = isinf(x) ? NaN : sin(x)
    op = x -> 0.75 + msin(10 * x) / exp(x)
    f = chebfun(op, dom, "splitting", "on")
    g = merge(f)
    gVals = feval(g, x)
    gExact = op.(x)
    err = norm(gVals - gExact, Inf)
    tol = 1e3 * eps() * vscale(f)
    @test err < tol

    #% Test for vertical scale invariance:
    g = chebfun(x -> 1 / (1 + 25 * x^2) + 1e-14 * sign(x), [-1, 0, 1])
    mg = merge(g)
    h = chebfun(x -> 100 * (1 / (1 + 25 * x^2) + 1e-14 * sign(x)), [-1, 0, 1])
    mh = merge(h)
    @test length(mg.funs) == length(mh.funs)
end
