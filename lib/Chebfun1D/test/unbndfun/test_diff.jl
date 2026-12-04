# Port of tests/unbndfun/test_diff.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct, feval
using Base: get
using Chebfun1D: unbndfun

@testset "unbndfun/diff" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))

    singPref = copy(pref)
    singPref.blowup = true

    # Seed for random number:
    Random.seed!(6178)

    ## Functions on [-inf inf]:

    # Set the domain:
    dom = [-Inf, Inf]
    domCheck = [-1e2, 1e2]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    op = x -> exp(-x^2)
    f = unbndfun(op, MStruct(domain = dom))
    g = diff(f, 2)
    op_g = x -> 4 * x^2 * exp(-x^2) - 2 * exp(-x^2)
    gVals = feval(g, x)
    gExact = op_g.(x)
    err = gVals - gExact
    @test norm(err, Inf) < 1e3 * eps() * vsm(g)

    op = x -> x^2 * exp(-x^2)
    f = unbndfun(op, MStruct(domain = dom))
    g = diff(f)
    op_g = x -> 2 * x * exp(-x^2) - 2 * x^3 * exp(-x^2)
    gVals = feval(g, x)
    gExact = op_g.(x)
    err = gVals - gExact
    @test norm(err, Inf) < 2e1 * eps() * vsm(g)

    op = x -> (1 - exp(-x^2)) / x
    f = unbndfun(op, MStruct(domain = dom))
    g = diff(f)
    op_g = x -> 2 * exp(-x^2) + (exp(-x^2) - 1) / x^2
    gVals = feval(g, x)
    gExact = op_g.(x)
    err = norm(gVals - gExact, Inf)
    @test err < 1e2 * eps() * vsm(g)

    op = x -> x^2 * (1 - exp(-x^2))
    f = unbndfun(op, MStruct(domain = dom, exponents = [2, 2]), singPref)
    g = diff(f)
    op_g = x -> 2 * x^3 * exp(-x^2) - 2 * x * (exp(-x^2) - 1)
    gVals = feval(g, x)
    gExact = op_g.(x)
    err = norm(gVals - gExact, Inf)
    tol = 1e7 * eps() * vsm(f)
    @test err < tol

    ## Functions on [a inf]:

    # Set the domain:
    dom = [1.0, Inf]
    domCheck = [1.0, 1e2]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    op = x -> exp(-x)
    f = unbndfun(op, MStruct(domain = dom))
    gVals = feval(f, x)
    gExact = op.(x)
    err = gVals - gExact
    @test norm(err, Inf) < 1e1 * eps() * vsm(f)

    op = x -> x * exp(-x)
    f = unbndfun(op, MStruct(domain = dom))
    gVals = feval(f, x)
    gExact = op.(x)
    err = gVals - gExact
    @test norm(err, Inf) < 10 * eps() * vsm(f)

    op = x -> (1 - exp(-x)) / x
    f = unbndfun(op, MStruct(domain = dom))
    gVals = feval(f, x)
    gExact = op.(x)
    err = gVals - gExact
    @test norm(err, Inf) < 1e1 * eps() * vsm(f)

    op = x -> 1 / x
    f = unbndfun(op, MStruct(domain = dom))
    gVals = feval(f, x)
    gExact = op.(x)
    err = gVals - gExact
    @test norm(err, Inf) < 1e1 * eps() * vsm(f)

    op = x -> x * (5 + exp(-x^3))
    f = unbndfun(op, MStruct(domain = dom, exponents = [0, 1]), pref)
    gVals = feval(f, x)
    gExact = op.(x)
    err = norm(gVals - gExact, Inf)
    tol = 1e2 * eps() * vsm(f)
    @test err < tol

    ## Functions on [-inf b]:

    # Set the domain:
    dom = [-Inf, -3 * pi]
    domCheck = [-1e6, -3 * pi]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    op = x -> exp(x)
    f = unbndfun(op, MStruct(domain = dom))
    gVals = feval(f, x)
    gExact = op.(x)
    err = gVals - gExact
    @test norm(err, Inf) < eps() * vsm(f)

    op = x -> x * exp(x)
    f = unbndfun(op, MStruct(domain = dom))
    gVals = feval(f, x)
    gExact = op.(x)
    err = gVals - gExact
    @test norm(err, Inf) < eps() * vsm(f)

    op = x -> (1 - exp(x)) / x
    f = unbndfun(op, MStruct(domain = dom))
    gVals = feval(f, x)
    gExact = op.(x)
    err = gVals - gExact
    @test norm(err, Inf) < eps() * vsm(f)

    op = x -> 1 / x
    f = unbndfun(op, MStruct(domain = dom))
    gVals = feval(f, x)
    gExact = op.(x)
    err = gVals - gExact
    @test norm(err, Inf) < eps() * vsm(f)

    op = x -> x * (5 + exp(x^3)) / (dom[2] - x)
    f = unbndfun(op, MStruct(domain = dom, exponents = [0, -1]), pref)
    gVals = feval(f, x)
    gExact = op.(x)
    err = gVals - gExact
    @test norm(err, Inf) < 1e1 * eps() * vsm(f)
end
