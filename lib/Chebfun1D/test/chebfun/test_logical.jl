# Port of tests/chebfun/test_logical.m
using ChebfunCore, Chebfun1D, Test

@testset "chebfun/logical" begin
    pref = chebfunpref()

    # Generate a few random points to use as test values.
    seedRNG(6178)
    x = 2 .* rand(100) .- 1

    # Check a few basic cases.
    f = chebfun(x -> sin(2x), [-1, 1], pref)
    g = logical(f)
    @test g.pointValues == reshape([1, 0, 1], :, 1) && all(feval(g, x) .== 1)

    f = chebfun(x -> exp(x), [-1, -0.5, 0.5, 1], pref)
    g = logical(f)
    @test all(g.pointValues .== 1) && all(feval(g, x) .== 1)

    f = chebfun(x -> 0 * x, [-1, -0.5, 0.5, 1], pref)
    g = logical(f)
    @test all(g.pointValues .== 0) && all(feval(g, x) .== 0)

    f = chebfun(x -> 0 * x + 1, [-1, -0.5, 0.5, 1], pref)
    g = logical(f)
    @test all(g.pointValues .== 1) && all(feval(g, x) .== 1)

    # Check complex chebfun.
    f = chebfun(x -> exp(im * x) * sin(x), [-1, -0.5, 0.5, 1], pref)
    g = logical(f)
    @test g.pointValues == reshape([1, 1, 0, 1, 1], :, 1) && all(feval(g, x) .== 1)

    # Check array-valued chebfun.
    f = chebfun(x -> [sin(x), exp(x)], [-1, -0.5, 0.5, 1], pref)
    g = logical(f)
    @test g.pointValues == permutedims([1 1 0 1 1; 1 1 1 1 1]) && all(feval(g, x) .== 1)

    ## Test for singular function:

    # define the domain:
    dom = [-2, 7]

    op = x -> sin(30x) / ((x - dom[1]) * (x - dom[2]))
    f = chebfun(op, dom, "exps", [-1, -1], "splitting", "on")
    h = logical(f)

    # check values:

    # Generate a few random points to use as test values:
    x = (dom[2] - dom[1]) .* rand(100) .+ dom[1]

    fval = feval(h, x)
    err = fval .- 1
    @test !any(err .!= 0)

    r = roots(f)
    @test !any(h(r) .!= 0)

    ## Test for function defined on unbounded domain:

    # Functions on [-inf b]:

    # Set the domain:
    dom = [-Inf, 0, 3 * pi]
    domCheck = [-1e6, 3 * pi]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    # Blow-up function:
    op = x -> 5 + exp(x^3)
    opExact = x -> op.(x) .!= 0
    # (MATLAB cell input {op 0} -> Any[op, 0].)
    f = chebfun(Any[op, 0], dom)
    g = logical(f)
    gVals = feval(g, x)
    gExact = opExact(x)
    err = gVals - gExact
    @test !any(err .!= 0)
end
