# Port of tests/chebfun/test_abs.m
using Chebfun, Test, LinearAlgebra, Random, SpecialFunctions
using Chebfun: restrict, normest, quasi2cheb, mpower
using Statistics: mean

@testset "chebfun/abs" begin

    # MATLAB sin(+-Inf) = NaN (Julia's sin throws a DomainError); the
    # constructor samples ops at +-Inf on unbounded domains.
    sinInf(x) = isinf(x) ? NaN : sin(x)
    pref = chebfunpref()

    # Initialise random vectors:
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1
    x2 = 101 .* rand(300) .- 1
    x3 = 4 .* rand(100) .- 2

    ## Simple tests

    # This should not introduce a break at zero:
    # (MATLAB: chebfun('x.^2', pref).)
    f = chebfun(x -> x^2, pref)
    f1 = abs(f)
    @test (length(f1.funs) == 1) || (length(f1.funs) == 2)   # Either is OK.

    # Test positivity:
    f = chebfun(x -> cos(3 * x), pref)
    f1 = abs(f)
    @test all(feval(f1, x) .>= 0)

    # Test if pointValues are dealt with correctly:
    f = restrict(f + 2, sort(x))
    f.pointValues = x
    f1 = abs(f)
    @test all(vec(f1.pointValues) .== abs.(x))

    # Test also on longer intervals:
    f = chebfun(x -> x, [-1, 100], pref)
    f1 = abs(f)
    @test all(feval(f1, x2) .>= 0)

    # Test functions with breakpoints:
    f = chebfun(x -> x, [-1, eps(), 1], pref)
    f1 = abs(f)
    f = chebfun(x -> abs(x), [-1, 0, 1], pref)
    tol = 10 * eps() * get(f, "hscale")
    @test normest(f - f1) < tol

    # The absolute value of all points on the unit circle should be 1:
    f = chebfun(x -> exp(im * x), pref)
    g = abs(f)
    tol = 10 * eps() * get(g, "hscale")
    @test normest(g - 1) < tol

    # Real, imaginary and complex CHEBFUN objects:
    dom = collect(-2.0:2.0)
    fHandle = [x -> sin(pi * x), x -> -sin(pi * x), x -> sin(pi * x), x -> -sin(pi * x)]
    f = chebfun(fHandle, dom, pref)
    tol = 20 * eps() * get(f, "hscale")

    ## Real CHEBFUN
    gHandle1 = x -> sin(pi * x)
    g = chebfun(x -> gHandle1(x), dom, pref)
    g1 = abs(g)
    @test length(g1.funs) == 4                                   # pass(2,1)
    @test normest(f - g1) < tol
    @test all(vec(g1.pointValues) .== abs.(sin.(pi .* dom)))
    h1 = chebfun(x -> abs(gHandle1(x)), dom, pref)
    @test length(h1.funs) == 4
    @test normest(f - h1) < tol
    @test all(vec(h1.pointValues) .== abs.(sin.(pi .* dom)))

    ## Imaginary CHEBFUN
    gHandle2 = x -> im * cos(pi * (x - 0.5))
    g = chebfun(x -> gHandle2(x), dom, pref)
    g2 = abs(g)
    @test length(g2.funs) == 4                                   # pass(3,1)
    @test normest(f - g2) < tol
    @test isreal(g2)
    h2 = chebfun(x -> abs(gHandle2(x)), dom, pref)
    @test length(h2.funs) == 4
    @test normest(f - h2) < tol
    @test isreal(h2)

    ## Complex CHEBFUN
    f1 = sqrt(2) * f
    g = chebfun(x -> gHandle1(x) + gHandle2(x), dom, pref)
    g3 = abs(g)
    @test length(g3.funs) == 4                                   # pass(4,1)
    @test normest(f1 - g3) < tol
    @test isreal(g3)
    h3 = chebfun(x -> abs(gHandle1(x) + gHandle2(x)), dom, pref)
    @test length(h3.funs) == 4
    @test normest(f1 - h3) < tol
    @test isreal(h3)

    ## Array-valued CHEBFUN
    f1 = chebfun(x -> [feval(f, x), feval(f, x)], dom, pref)
    gHandle3 = x -> cos(pi * (x - 0.5))
    g = chebfun(x -> [gHandle1(x), gHandle3(x)], dom, pref)
    g4 = abs(g)
    @test length(g4.funs) == 4                                   # pass(5,1)
    @test normest(f1 - g4) < tol
    @test all(feval(g4, x3) .>= 0)
    h4 = chebfun(x -> abs.([gHandle1(x), gHandle3(x)]), dom, pref)
    @test length(h4.funs) == 4
    @test normest(f1 - h4) < tol
    @test all(feval(h4, x3) .>= 0)

    ## CHEBFUN Quasimatrix
    f1 = chebfun(x -> [feval(f, x), feval(f, x)], dom, pref)
    f1 = quasi2cheb(f1)
    g = chebfun(x -> [gHandle1(x), gHandle3(x)], dom, pref)
    g = quasi2cheb(g)
    g4 = abs(g)
    @test length(g4.funs) == 4                                   # pass(6,1)
    @test normest(f1 - g4) < tol
    @test all(feval(g4, x3) .>= 0)
    h4 = chebfun(x -> abs.([gHandle1(x), gHandle3(x)]), dom, pref)
    @test length(h4.funs) == 4
    @test normest(f1 - h4) < tol
    @test all(feval(h4, x3) .>= 0)

    ## A more complicated function:
    f = chebfun(x -> sin(im * x) * (im * x + exp(5im * x)))
    g = chebfun(x -> abs(sin(im * x) * (im * x + exp(5im * x))), [-1, 0, 1])
    h = abs(f)
    @test normest(g - h) < 100 * eps()                           # pass(7)

    ## Test on singular function:
    dom = [-2.0, 7.0]

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = (dom[2] - dom[1]) .* rand(100) .+ dom[1]

    pow = -1.64
    op = x -> (x - dom[1])^pow
    f = chebfun(op, dom, "exps", [pow, 0])
    g = abs(f)
    vals_g = feval(g, x)
    vals_exact = abs.(op.(x))
    err = vals_g - vals_exact
    @test norm(err, Inf) < 1e4 * eps() * norm(vals_exact, Inf)  # pass(7)

    ## piecewise smooth chebfun: smoothfun + singfun & splitting on.

    # define the domain:
    dom = [-1.0, 1.0]
    domCheck = [dom[1] + 0.1, dom[2] - 0.1]

    pow1 = -0.5
    pow2 = -1.2
    op = x -> sin(10 * x) * mpower(x - dom[1], pow1) * mpower(x - dom[2], pow2)
    f = chebfun(op, dom, "exps", [pow1, pow2], "splitting", "on")
    g = abs(f)

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    vals_g = feval(g, x)
    vals_check = op.(x)
    err = vals_g - abs.(vals_check)
    @test norm(err .- mean(err), Inf) < 100 * eps() * norm(vals_check, Inf)   # pass(8)

    ## Tests for functions defined on unbounded domain:

    # Functions on [-inf inf]:
    dom = [-Inf, Inf]
    domCheck = [-1e2, 1e2]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    op = x -> (1 - exp(-x^2)) / x
    f = chebfun(op, dom)
    g = abs(f)
    gVals = feval(g, x)
    opAbs = x -> abs((1 - exp(-x^2)) / x)
    gExact = opAbs.(x)
    err = gVals - gExact
    @test norm(err, Inf) < 1e1 * eps() * vscale(g)              # pass(9)

    # Blow-up function:
    op = x -> -x^2 * (1 + exp(-x^2))
    f = chebfun(op, dom, "exps", [2, 2])
    g = abs(f)
    gVals = feval(g, x)
    opAbs = x -> abs(-x^2 * (1 + exp(-x^2)))
    gExact = opAbs.(x)
    err = gVals - gExact
    @test norm(err, Inf) < 1e5 * eps() * vscale(g)              # pass(10)

    # Functions on [a inf]:
    dom = [0, Inf]
    domCheck = [0, 100]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    op = x -> 0.75 + sinInf(10 * x) / exp(x)
    opAbs = x -> abs(0.75 + sin(10 * x) / exp(x))
    f = chebfun(op, dom)
    g = abs(f)
    gVals = feval(g, x)
    gExact = opAbs.(x)
    err = gVals - gExact
    @test norm(err, Inf) < 2e1 * eps() * vscale(g)              # pass(11)

    # test trig functions
    f = chebfun(x -> sin(3 * x), [0, 2 * pi], "trig")
    h = chebfun(x -> sin(3 * x), [0, 2 * pi])
    g = abs(f)
    tech = pref.tech
    @test get(g.funs[1], "tech") === tech                        # pass(12)
    @test norm(g - abs(h), Inf) < 1e4 * vscale(h) * eps()       # pass(13)
end
