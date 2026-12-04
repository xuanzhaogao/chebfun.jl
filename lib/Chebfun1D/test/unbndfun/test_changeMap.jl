# Port of tests/unbndfun/test_changeMap.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct, feval
using Base: get
using Chebfun1D: changeMap, unbndfun

@testset "unbndfun/changeMap" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))

    singPref = copy(pref)
    singPref.blowup = true

    # Seed for random number:
    Random.seed!(6178)

    ## Functions on [a inf]:

    # Set the domain:
    dom = [1.0, Inf]
    domCheck = [1.0, 1e2]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    # New domain:
    domNew = [7.0, Inf]
    xNew = domNew[1] .+ x .- dom[1]

    # Exponentially decaying function:
    op = x -> (1 - exp(-x)) / x
    f = unbndfun(op, MStruct(domain = dom))
    g = changeMap(f, domNew)
    fVals = feval(f, x)
    gVals = feval(g, xNew)
    err = fVals - gVals
    @test norm(err, Inf) < 1e1 * eps() * vsm(f)

    # Blow-up function:
    op = x -> x * (5 + exp(-x^3))
    f = unbndfun(op, MStruct(domain = dom, exponents = [0, 1]), singPref)
    g = changeMap(f, domNew)
    fVals = feval(f, x)
    gVals = feval(g, xNew)
    err = fVals - gVals
    @test norm(err, Inf) < 1e1 * eps() * vsm(f)

    ## Functions on [-inf b]:

    # Set the domain:
    dom = [-Inf, -3 * pi]
    domCheck = [-1e6, -3 * pi]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    # New domain:
    domNew = [-Inf, 200.0]
    xNew = domNew[2] .+ x .- dom[2]

    op = x -> x * exp(x)
    f = unbndfun(op, MStruct(domain = dom))
    fVals = feval(f, x)
    g = changeMap(f, domNew)
    gVals = feval(g, xNew)
    err = fVals - gVals
    @test norm(err, Inf) < eps() * vsm(f)

    # Blow-up function:
    op = x -> x * (5 + exp(x^3)) / (dom[2] - x)
    f = unbndfun(op, MStruct(domain = dom, exponents = [0, -1]), singPref)
    fVals = feval(f, x)
    g = changeMap(f, domNew)
    gVals = feval(g, xNew)
    err = fVals - gVals
    @test norm(err, Inf) < eps() * vsm(f)
end
