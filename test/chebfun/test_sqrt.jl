# Port of tests/chebfun/test_sqrt.m
# (MATLAB sqrt of negative reals is complex: msqrt in the exact values.
# MATLAB norm(A, inf) of a matrix is the max row sum: mnorm.)
using Chebfun, Test, LinearAlgebra, Random, SpecialFunctions
using Chebfun: msqrt, mnorm

@testset "chebfun/sqrt" begin

    # MATLAB sin(+-Inf) = NaN (Julia's sin throws a DomainError); the
    # constructor samples ops at +-Inf on unbounded domains.
    sinInf(x) = isinf(x) ? NaN : sin(x)
    pref = chebfunpref()

    # Define a domain:
    dom = [-2.0, 7.0]

    # Generate a few random points to use as test values:
    Random.seed!(6178)
    x = sort((dom[2] - dom[1]) .* rand(100) .+ dom[1])

    ## A positive function (the Runge function):
    op = x -> 1 / (1 + 25 * x^2)
    opExact = x -> 1 / sqrt(1 + 25 * x^2)

    f = chebfun(op, dom, pref)
    g = sqrt(f)
    vals_g = feval(g, x)

    vals_exact = opExact.(x)
    err = vals_g - vals_exact
    @test norm(err, Inf) < 1e2 * eps() * norm(vals_exact, Inf)   # pass(1)

    ## A piece-wise smooth case:
    op = x -> sin(50 * x)^2 + 1
    opExact = x -> sqrt(sin(50 * x)^2 + 1)

    f = chebfun(op, dom, "splitting", "on")
    g = sqrt(f)
    vals_g = feval(g, x)

    vals_exact = opExact.(x)
    err = vals_g - vals_exact
    @test norm(err, Inf) < 1e2 * eps() * norm(vals_exact, Inf)   # pass(2)

    ## A complex piece-wise case:
    op = x -> sin(50 * x)
    opExact = xs -> msqrt(sin.(50 .* xs))

    pref.splitting = true
    f = chebfun(op, dom, pref)
    g = sqrt(f)
    vals_g = feval(g, x)

    vals_exact = opExact(x)
    err = norm(vals_g - vals_exact, Inf)
    tol = 1e4 * eps() * norm(vals_exact, Inf)
    @test err < tol                                             # pass(3)

    ## Another complex piece-wise case:
    op = x -> sin(50 * x) + im * cos(30 * x)
    opExact = x -> sqrt(sin(50 * x) + im * cos(30 * x))

    pref.splitting = true
    f = chebfun(op, dom, pref)
    g = sqrt(f)
    vals_g = feval(g, x)

    vals_exact = opExact.(x)
    err = vals_g - vals_exact
    @test norm(err, Inf) < 1e4 * eps() * norm(vals_exact, Inf)   # pass(4)

    ## An array-valued CHEBFUN:
    op = x -> [sin(x), sin(x) - 0.5]
    opExact = xs -> [msqrt(sin.(xs)) msqrt(sin.(xs) .- 0.5)]
    f = chebfun(op, dom)
    g = sqrt(f)
    vals_g = feval(g, x)

    vals_exact = opExact(x)
    err = mnorm(vals_g - vals_exact, Inf)
    tol = 1e3 * eps() * mnorm(vals_exact, Inf)
    @test err < tol                                             # pass(5)

    ## A positive piece-wise example with singularities:

    # Generate a few random points to use as test values:
    domCheck = [dom[1] + 0.1, dom[2] - 0.1]
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    pow = -1.5
    op = x -> (sin(50 * x)^2 + 1) * (x - dom[1])^pow
    opExact = x -> sqrt(sin(50 * x)^2 + 1) * (x - dom[1])^(pow / 2)

    f = chebfun(op, dom, "exps", [pow, 0], "splitting", "on")
    g = sqrt(f)
    vals_g = feval(g, x)

    vals_exact = opExact.(x)
    err = vals_g - vals_exact
    @test norm(err, Inf) < 1e2 * eps() * norm(vals_exact, Inf)   # pass(6)

    ####################### function on unbounded domain: ######################

    ## Functions on [-inf inf]:

    # Set the domain:
    dom = [-Inf, Inf]
    domCheck = [-1e2, 1e2]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    # A function converging to constant values at -Inf and Inf:
    op = x -> x^2 * exp(-x^2) + 2
    opg = x -> sqrt(x^2 * exp(-x^2) + 2)
    f = chebfun(op, dom)
    g = sqrt(f)
    gVals = feval(g, x)
    gExact = opg.(x)
    err = gVals - gExact
    @test norm(err, Inf) < 1e2 * eps() * vscale(g)              # pass(7)

    # Blow-up function:
    op = x -> x^2 * (1 - exp(-x^2)) + 2
    opg = x -> sqrt(x^2 * (1 - exp(-x^2)) + 2)
    f = chebfun(op, dom, "exps", [2, 2])
    g = sqrt(f)
    gVals = feval(g, x)
    gExact = opg.(x)
    err = gVals - gExact
    @test norm(err, Inf) < 1e4 * eps() * vscale(g)              # pass(8)

    ## Functions on [a inf]:

    # Set the domain:
    dom = [1, Inf]
    domCheck = [1, 1e2]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    # Integer power of a function converging to a constant at Inf:
    op = x -> x * exp(-x) + 3
    opg = x -> sqrt(x * exp(-x) + 3)
    f = chebfun(op, dom)
    g = sqrt(f)
    gVals = feval(g, x)
    gExact = opg.(x)
    err = gVals - gExact
    @test norm(err, Inf) < 1e2 * eps() * vscale(g)              # pass(9)

    # Oscillatory function with varying sign and integer power:
    op = x -> 0.1 + sinInf(10 * x) / exp(x)
    opg = x -> sqrt(0.1 + sin(10 * x) / exp(x))
    f = chebfun(op, dom, "splitting", "on")
    g = sqrt(f)
    gVals = feval(g, x)
    gExact = opg.(x)
    err = gVals - gExact
    @test norm(err, Inf) < 1e5 * eps() * vscale(g)              # pass(10)

    # Blow-up function and negative integer power:
    op = x -> x * (5 + exp(-x^3))
    opg = x -> sqrt(x * (5 + exp(-x^3)))
    f = chebfun(op, dom, "exps", [0, 1])
    g = sqrt(f)
    gVals = feval(g, x)
    gExact = opg.(x)
    err = gVals - gExact
    @test norm(err, Inf) < 1e2 * eps() * vscale(g)              # pass(11)
end
