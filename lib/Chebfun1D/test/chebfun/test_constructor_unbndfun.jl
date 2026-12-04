# Port of tests/chebfun/test_constructor_unbndfun.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: vscale, evalop, mnorm

@testset "chebfun/constructor_unbndfun" begin
    pref = chebfunpref()

    # (The MATLAB test does not seed the random number generator; we do, to
    # make the checks reproducible.  Some ops, e.g. (1-exp(-x^2))/x, lose
    # accuracy by cancellation near x = 0, in MATLAB as well.)
    seedRNG(6178)

    ## Functions on [-inf inf]:

    # Set the domain:
    dom = [-Inf, Inf]
    domCheck = [-1e2, 1e2]

    # Generate a few random points to use as test values:
    x = diff(domCheck)[1] .* rand(100) .+ domCheck[1]

    op = x -> exp(-x^2)
    f = chebfun(op, dom)
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals .- fExact
    @test norm(err, Inf) < 1e1 * eps() * vscale(f)

    op = x -> x^2 * exp(-x^2)
    f = chebfun(op, dom)
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals .- fExact
    @test norm(err, Inf) < 1e1 * eps() * vscale(f)

    op = x -> (1 - exp(-x^2)) / x
    f = chebfun(op, dom)
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals .- fExact
    @test norm(err, Inf) < 1e1 * eps() * vscale(f)

    # Blow-up function:
    op = x -> x^2 * (1 - exp(-x^2))
    f = chebfun(op, dom, "exps", [2 2])
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals .- fExact
    @test norm(err, Inf) < 1e5 * eps() * vscale(f)

    ## Functions on [a inf]:

    # Set the domain:
    dom = [1, Inf]
    domCheck = [1, 1e2]

    # Generate a few random points to use as test values:
    x = diff(domCheck)[1] .* rand(100) .+ domCheck[1]

    op = x -> exp(-x)
    f = chebfun(op, dom)
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals .- fExact
    @test norm(err, Inf) < 1e1 * eps() * vscale(f)

    op = x -> x * exp(-x)
    f = chebfun(op, dom)
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals .- fExact
    @test norm(err, Inf) < 1e1 * eps() * vscale(f)

    op = x -> (1 - exp(-x)) / x
    f = chebfun(op, dom)
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals .- fExact
    @test norm(err, Inf) < 1e1 * eps() * vscale(f)

    op = x -> 1 / x
    f = chebfun(op, dom)
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals .- fExact
    @test norm(err, Inf) < 1e1 * eps() * vscale(f)

    # Blow-up function:
    op = x -> x * (5 + exp(-x^3))
    f = chebfun(op, dom, "exps", [0 1])
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals .- fExact
    @test norm(err, Inf) < 1e2 * eps() * vscale(f)

    ## Functions on [-inf b]:

    # Set the domain:
    dom = [-Inf, -3 * pi]
    domCheck = [-1e6, -3 * pi]

    # Generate a few random points to use as test values:
    x = diff(domCheck)[1] .* rand(100) .+ domCheck[1]

    op = x -> exp(x)
    f = chebfun(op, dom)
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals .- fExact
    @test norm(err, Inf) < 1e1 * eps() * vscale(f)

    op = x -> x * exp(x)
    f = chebfun(op, dom)
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals .- fExact
    @test norm(err, Inf) < 1e1 * eps() * vscale(f)

    op = x -> (1 - exp(x)) / x
    f = chebfun(op, dom)
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals .- fExact
    @test norm(err, Inf) < 1e1 * eps() * vscale(f)

    op = x -> 1 / x
    f = chebfun(op, dom)
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals .- fExact
    @test norm(err, Inf) < 1e1 * eps() * vscale(f)

    # Blow-up function:
    op = x -> x * (5 + exp(x^3)) / (dom[2] - x)
    f = chebfun(op, dom, "exps", [0 -1])
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals .- fExact
    @test norm(err, Inf) < 1e1 * eps() * vscale(f)

    # Array-valued function:
    # (err is 100 x 3: MATLAB's norm(err, inf) is the matrix infinity norm.)
    op = x -> [exp(x), x * exp(x), (1 - exp(x)) / x]
    f = chebfun(op, dom)
    fVals = feval(f, x)
    fExact = evalop(op, x)
    err = fVals .- fExact
    @test mnorm(err, Inf) < 1e2 * maximum(eps() .* vscale(f))
end
