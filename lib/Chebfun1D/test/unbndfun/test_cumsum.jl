# Port of tests/unbndfun/test_cumsum.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using ChebfunCore: MStruct, feval, mnorm
using Base: get
using Chebfun1D: unbndfun

@testset "unbndfun/cumsum" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))
    s = x -> x isa AbstractArray ? x[1] : x      # 1x1 result -> scalar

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
    g = cumsum(f)

    gVals = feval(g, x)
    opg = x -> sqrt(pi) * erf(x) / 2 + sqrt(pi) / 2
    gExact = opg.(x)
    errg = norm(gVals - gExact, Inf)
    tol = 5e4 * eps() * vsm(g)
    @test errg < tol

    # [TODO]: Revive when log is ready.  (MATLAB: pass(2) = 1.)

    ## Functions on [a inf]:

    # Set the domain:
    dom = [1.0, Inf]
    domCheck = [1.0, 1e2]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    op = x -> x * exp(-x)
    f = unbndfun(op, MStruct(domain = dom))
    g = cumsum(f)
    gVals = feval(g, x)

    opg = x -> -exp(-x) * (x + 1) + 2 * exp(-1)
    gExact = opg.(x)
    err = gVals - gExact
    @test norm(err, Inf) < 1e6 * eps() * vsm(g)

    # Blow-up function:
    op = x -> 5 * x
    f = unbndfun(op, MStruct(domain = dom, exponents = [0, 1]), singPref)
    g = cumsum(f)
    gVals = feval(g, x)

    glval = s(get(g, :lval))
    opg = x -> 5 * x^2 / 2 - 5 / 2 + glval
    gExact = opg.(x)
    err = norm(gVals - gExact, Inf)
    tol = 200 * eps() * vsm(g)
    @test err < tol

    ## Functions on [-inf b]:

    # Set the domain:
    dom = [-Inf, -3 * pi]
    domCheck = [-1e6, -3 * pi]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    op = x -> exp(x)
    f = unbndfun(op, MStruct(domain = dom))
    g = cumsum(f)
    gVals = feval(g, x)

    opg = x -> exp(x)
    gExact = opg.(x)
    err = norm(gVals - gExact, Inf)
    tol = 1e5 * eps() * vsm(g)
    @test err < tol

    ## Array-valued function:
    op = x -> [exp(x), x * exp(x)]
    f = unbndfun(op, MStruct(domain = dom))
    g = cumsum(f)
    gVals = feval(g, x)

    gExact = [exp.(x) exp.(x) .* (x .- 1)]
    err = mnorm(gVals - gExact, Inf)
    tol = 5e5 * eps() * vsm(g)
    @test err < tol

    ## Test on cumulative sum over the columns
    h = cumsum(f, 2)
    hVals = feval(h, x)

    hExact = [exp.(x) exp.(x) .* (x .+ 1)]
    err = hVals - hExact
    @test mnorm(err, Inf) < 1e1 * eps() * vsm(h)
end
