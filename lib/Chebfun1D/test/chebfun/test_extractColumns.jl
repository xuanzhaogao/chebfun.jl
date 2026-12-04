# Port of tests/chebfun/test_extractColumns.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra

@testset "chebfun/extractColumns" begin
    pref = chebfunpref()

    f = chebfun(x -> [sin(x), cos(x), exp(x)], pref)
    g = chebfun(x -> [sin(x), cos(x)], pref)
    h = extractColumns(f, 1:2)
    @test size(h, 2) == 2 && normest(g - h) < eps() &&
          opnorm(g.pointValues - h.pointValues, Inf) < eps()
    # (MATLAB subsref f(:,1:2).)
    h = f(:, 1:2)
    @test size(h, 2) == 2 && normest(g - h) < eps() &&
          opnorm(g.pointValues - h.pointValues, Inf) < eps()

    g = chebfun(x -> [sin(x), sin(x), exp(x), cos(x)], pref)
    h = extractColumns(f, [1, 1, 3, 2])
    @test size(h, 2) == 4 && normest(g - h) < 1e1 * eps() &&
          opnorm(g.pointValues - h.pointValues, Inf) < 1e1 * eps()

    ## Test on function defined on unbounded domain:

    # Functions on [-inf b]:

    # Set the domain:
    dom = [-Inf, -3 * pi]
    domCheck = [-1e6, -3 * pi]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    # Array-valued function:
    op = x -> [exp(x), x * exp(x), (1 - exp(x)) / x]
    opg = x -> [x .* exp.(x) (1 .- exp.(x)) ./ x (1 .- exp.(x)) ./ x exp.(x)]

    f = chebfun(op, dom)
    g = extractColumns(f, [2, 3, 3, 1])
    gVals = feval(g, x)
    gExact = opg(x)
    err = gVals - gExact

    @test opnorm(err, Inf) < 1e2 * eps() * vscale(f)
end
