# Port of tests/unbndfun/test_mrdivide.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct, feval, mnorm
using Base: get
using Chebfun1D: unbndfun

@testset "unbndfun/mrdivide" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))

    Random.seed!(0)
    # Set the domain:
    dom = [-Inf, 3 * pi]
    domCheck = [-1e6, 3 * pi]

    ## Generate a few random points to use as test values:
    Random.seed!(6178)
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    # Case 1: X*B = A, where B is a scalar and A is an array-valued UNBNDFUN
    #         ==> X = A/B, i.e. UNBNDFUN / double

    op = x -> [exp(x), x * exp(x), (1 - exp(x)) / x]
    A = unbndfun(op, MStruct(domain = dom))
    B = 3
    X = A / B
    XVals = feval(X, x)
    XExact = [exp.(x) ./ 3 x .* exp.(x) ./ 3 (1 .- exp.(x)) ./ (3 .* x)]
    err = XVals - XExact
    @test mnorm(err, Inf) < 1e1 * eps() * vsm(X)

    ## Case 2: X*B = A, where B is a numerical matrix and A is an
    #         array-valued UNBNDFUN ==> X = A/B, i.e. UNBNDFUN / numerical
    #         matrix

    op = x -> [exp(x), x * exp(x), (1 - exp(x)) / x]
    A = unbndfun(op, MStruct(domain = dom))
    B = rand(3, 3)
    X = A / B
    res = X * B - A
    err = feval(res, x)
    @test norm(vec(err), Inf) < 1e1 * eps() * vsm(X)
end
