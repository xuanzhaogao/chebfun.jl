# Port of tests/chebfun/test_sign.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using ChebfunCore: restrict, normest

@testset "chebfun/sign" begin
    # (A MATLAB cell array of constants {c1, c2, ...} is a tuple (c1, c2, ...).)
    pref = chebfunpref()

    # Initialise random vector:
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1
    hvsde = x -> 0.5 * (sign(x) + 1)

    ## Simple tests
    pref.splitting = false
    f = chebfun(x -> x^2, pref)     # (MATLAB: chebfun('x.^2', pref))
    tol = eps() * get(f, "hscale")
    f1 = sign(f)
    @test all(feval(f1, x) .== 1)                               # pass(1,1)

    # Test if pointValues are dealt with correctly:
    f = chebfun(x -> cos(pi * x) + 2, sort(x), pref)
    f.pointValues = -pi .* ones(length(f.domain), 1)    # (MATLAB: f.ends)
    f1 = sign(f)
    @test all(f1.pointValues .== -1)                            # pass(1,2)

    # Test also on longer intervals:
    f = chebfun(x -> x, [-1, 100], pref)
    f1 = sign(f)
    h = chebfun((-1, 1), [-1, 0, 100])
    @test normest(h - f1) < tol                                 # pass(1,3)

    # Test functions with breakpoints:
    f = chebfun(x -> x, [-1, 1e-10, 1], pref)
    f1 = sign(f)
    h = restrict(h, [-1, 1])
    @test normest(f1 - h) < tol                                 # pass(1,4)

    # Real, imaginary and complex CHEBFUN objects:
    dom = collect(-3.0:3.0)
    f = chebfun((-1, 1, -1, 1, -1, 1), dom)

    ## Real CHEBFUN
    gHandle1 = x -> sin(pi * x)
    g = chebfun(x -> gHandle1(x), dom, pref)
    g1 = sign(g)
    @test length(g1.funs) == 6                                  # pass(2,1)
    @test normest(f - g1) < tol                                 # pass(2,2)
    pref.splitting = true
    h1 = chebfun(x -> sign(gHandle1(x)), dom, pref)
    @test length(h1.funs) == 6                                  # pass(2,3)
    @test normest(f - h1) < 100 * tol                           # pass(2,4)

    ## Array-valued CHEBFUN
    f1 = chebfun(x -> [feval(f, x), feval(f, x)], dom, pref)
    gHandle2 = x -> cos(pi * (x - 0.5))
    g = chebfun(x -> [gHandle1(x), gHandle2(x)], dom, pref)
    g4 = sign(g)
    @test length(g4.funs) == 6                                  # pass(3,1)
    @test normest(f1 - g4) < 1e1 * tol                          # pass(3,2)

    h4 = chebfun(x -> sign.([gHandle1(x), gHandle2(x)]), dom, pref)
    @test length(h4.funs) == 6                                  # pass(3,3)
    @test normest(f1 - h4) < tol                                # pass(3,4)

    ## A more complicated function:
    f = chebfun(x -> sin(im * x) * (im * x + exp(5im * x)))
    g = chebfun(x -> sign(sin(im * x) * (im * x + exp(5im * x))), [-1, 0, 1],
                "extrapolate", "on")
    h = sign(f)
    @test normest(g - h) < 1e4 * eps() * length(h)              # pass(4)

    ## Test sign() for a complex-valued CHEBFUN.
    f = chebfun(x -> exp(2 * pi * im * x) / (1 + (x - 0.1)^2), [-1, 1])
    h = sign(f)
    h_exact = x -> exp(2 * pi * im * x)
    @test norm(feval(h, x) - h_exact.(x), Inf) < 1e2 * vscale(h) * eps()   # pass(5)

    ## Test on singular function: a real case

    # Set a domain:
    dom = [-2.0, 7.0]

    # Generate a few random points to use as test values:
    x = (dom[2] - dom[1]) .* rand(100) .+ dom[1]

    pow = -0.5
    op = x -> (dom[2] - x)^pow * (sin(10 * x)^2)
    f = chebfun(op, dom, "exps", [0, pow], "splitting", "on")
    s = sign(f)
    @test norm(feval(s - 1, x), Inf) < eps()                    # pass(6)

    ## Test on singular function: a complex case

    # Set a domain:
    dom = [-1.0, 1.0]

    # Generate a few random points to use as test values:
    x = (dom[2] - dom[1]) .* rand(100) .+ dom[1]

    pow = -0.5
    op = x -> (dom[2] - x)^pow * exp(2 * pi * im * x)
    f = chebfun(op, dom, "exps", [0, pow], "splitting", "on")
    s = sign(f)
    s_exact = x -> exp(2 * pi * im * x)
    vals_s = feval(s, x)
    vals_exact = s_exact.(x)
    err = vals_s - vals_exact
    @test norm(err, Inf) < 1e1 * eps() * get(s, "vscale")       # pass(7)

    ## Functions on [-inf inf]:

    # Set the domain:
    dom = [-Inf, Inf]
    domCheck = [-1e2, 1e2]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    op = x -> (1 - exp(-x^2)) / x
    f = chebfun(op, dom)
    s = sign(f)
    sVals = feval(s, x)
    op = x -> 2 * hvsde(x) - 1
    sExact = op.(x)
    err = sVals - sExact
    @test norm(err, Inf) == 0                                   # pass(8)
end
