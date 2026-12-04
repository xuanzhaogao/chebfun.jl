# Port of tests/unbndfun/test_compose.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct, feval, compose
using Base: get
using Chebfun1D: unbndfun

@testset "unbndfun/compose" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))

    # Set the domain:
    dom = [0.0, Inf]
    domCheck = [0.0, 1e2]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    ## Compose an UNBNDFUN with an operator (OP(F)):

    opf = x -> exp(-x)
    opg = x -> sin(exp(-x))
    f = unbndfun(opf, MStruct(domain = dom))
    g = compose(f, sin)
    gVals = feval(g, x)
    gExact = opg.(x)
    err = gVals - gExact
    @test norm(err, Inf) < 1e1 * eps() * vsm(g)

    ## Compose two UNBNDFUNs (F + G):

    opf = x -> exp(-x)
    opg = x -> x * exp(-x)
    oph = x -> (x + 1) * exp(-x)
    f = unbndfun(opf, MStruct(domain = dom))
    g = unbndfun(opg, MStruct(domain = dom))
    h = compose(f, +, g)
    hVals = feval(h, x)
    hExact = oph.(x)
    err = hVals - hExact
    @test norm(err, Inf) < 1e1 * eps() * vsm(h)

    ## Compose an UNBNDFUN with a BNDFUN (G(F)):

    opf = x -> exp(-x)
    opg = x -> cos(x)
    oph = x -> cos(exp(-x))
    f = unbndfun(opf, MStruct(domain = dom))
    g = bndfun(opg, MStruct(domain = [-1, 1]))
    h = compose(f, g)
    hVals = feval(h, x)
    hExact = oph.(x)
    err = hVals - hExact
    @test norm(err, Inf) < 1e1 * eps() * vsm(h)
end
