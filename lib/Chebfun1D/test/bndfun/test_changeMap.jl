# Port of tests/bndfun/test_changeMap.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct, feval
using Base: get
using Chebfun1D: changeMap

@testset "bndfun/changeMap" begin
    pref = chebfunpref()
    vs = f -> maximum(get(f, :vscale))

    # Test with two domains:
    dom1 = [-3.0, 1.0]
    dom2 = [-2.0, 7.0]
    a, b = dom1
    c, d = dom2

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = (dom1[2] - dom1[1]) .* rand(100) .+ dom1[1]
    y = c .* (b .- x) ./ (b - a) .+ d .* (x .- a) ./ (b - a)

    f = bndfun(x -> 1 / (1 + x^2), MStruct(domain = dom1), pref)

    # Change from dom1 to dom2.
    g = changeMap(f, dom2)
    gv = feval(g, y)
    fv = feval(f, x)
    @test norm(gv - fv, Inf) < 10 * vs(f) * eps()

    # Change from dom2 to dom1.
    f = changeMap(g, dom1)
    fv = feval(f, x)
    gv = feval(g, y)
    @test norm(fv - gv, Inf) < 10 * vs(f) * eps()

    ## tests on singfun:
    pref.blowup = true
    op = x -> 1 / ((x - a) * (x - b))
    f = bndfun(op, MStruct(domain = dom1), pref)

    # Change from dom1 to dom2.
    g = changeMap(f, dom2)
    gv = feval(g, y)
    fv = feval(f, x)
    @test all(abs.(gv - fv) .< 1e4 .* abs.(op.(x)) .* vs(f) .* eps())

    # Change from dom2 to dom1.
    f = changeMap(g, dom1)
    fv = feval(f, x)
    gv = feval(g, y)
    @test all(abs.(fv - gv) .< 1e4 .* abs.(op.(x)) .* vs(f) .* eps())
end
