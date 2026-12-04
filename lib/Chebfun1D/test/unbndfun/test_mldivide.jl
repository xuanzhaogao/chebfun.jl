# Port of tests/unbndfun/test_mldivide.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct, feval
using Base: get
using Chebfun1D: unbndfun

@testset "unbndfun/mldivide" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))

    # Set the domain:
    dom = [-Inf, 3 * pi]
    domCheck = [-1e6, 3 * pi]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    # A*X = B, where both A and B are UNBNDFUNs ==> X = A\B

    opA = x -> [exp(x), x * exp(x), (1 - exp(x)) / x]
    A = unbndfun(opA, MStruct(domain = dom))
    opB = x -> [(2 * x + 1) * exp(x), exp(x), 2 * (1 - exp(x)) / x]
    B = unbndfun(opB, MStruct(domain = dom))
    X = A \ B
    res = A * X - B
    err = feval(res, x)
    @test norm(vec(err), Inf) < 1e1 * max(eps() * vsm(A), eps() * vsm(B))
end
