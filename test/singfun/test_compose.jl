# Port of tests/singfun/test_compose.m
using Chebfun, Test, LinearAlgebra, Random
using Chebfun: MStruct

@testset "singfun/compose" begin
    pref = chebfunpref()

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    d = 2
    x = 2 * (1 - 10.0^(-d)) .* rand(100) .- (1 - 10.0^(-d))

    # Composition of two SINGFUNs - OP(F, G):
    data = MStruct()
    data.exponents = [-1, 0]
    f = singfun(x -> sin(x) / (x + 1), data, pref)
    g = singfun(x -> cos(x) / (x + 1), data, pref)
    data.exponents = [-1, 0]
    h = compose(f, +, g, data, pref)
    op = x -> (sin(x) + cos(x)) / (x + 1)
    hVals = feval(h, x)
    hExact = op.(x)
    err = hVals - hExact
    @test norm(err, Inf) < 1e3 * eps() * first(get(h, :vscale))

    # Composition of an operator and a SINGFUN - OP(F)
    data.exponents = [0.5, 0]
    f = singfun(x -> sqrt(x + 1), data, pref)
    h = compose(f, sin)
    op = x -> sin(sqrt(x + 1))
    hVals = feval(h, x)
    hExact = op.(x)
    err = hVals - hExact
    @test norm(err, Inf) < 1e1 * eps() * first(get(h, :vscale))

    # Composition of a SMOOTHFUN and a SINGFUN - G(F)
    data.exponents = [0.5, 0]
    f = singfun(x -> sqrt(x + 1), data, pref)
    g = chebtech2(x -> cos(x))
    h = compose(f, g)
    op = x -> cos(sqrt(x + 1))
    hVals = feval(h, x)
    hExact = op.(x)
    err = hVals - hExact
    @test norm(err, Inf) < 1e4 * eps() * first(get(h, :vscale))
end
