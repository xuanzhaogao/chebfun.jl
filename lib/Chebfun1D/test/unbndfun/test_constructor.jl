# Port of tests/unbndfun/test_constructor.m (unbndfun constructor and
# unbndfun/feval).
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct, feval, mnorm
using Base: get
using Chebfun1D: unbndfun

@testset "unbndfun/constructor" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))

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
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals - fExact
    @test norm(err, Inf) < 1e1 * eps() * vsm(f)

    op = x -> x^2 * exp(-x^2)
    f = unbndfun(op, MStruct(domain = dom))
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals - fExact
    @test norm(err, Inf) < 1e1 * eps() * vsm(f)

    op = x -> (1 - exp(-x^2)) / x
    f = unbndfun(op, MStruct(domain = dom))
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals - fExact
    @test norm(err, Inf) < 1e1 * eps() * vsm(f)

    # Blow-up function:
    op = x -> x^2 * (1 - exp(-x^2))
    f = unbndfun(op, MStruct(domain = dom, exponents = [2, 2]), singPref)
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals - fExact
    @test norm(err, Inf) < 1e5 * eps() * vsm(f)

    ## Functions on [a inf]:

    # Set the domain:
    dom = [1.0, Inf]
    domCheck = [1.0, 1e2]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    op = x -> exp(-x)
    f = unbndfun(op, MStruct(domain = dom))
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals - fExact
    @test norm(err, Inf) < 1e1 * eps() * vsm(f)

    op = x -> x * exp(-x)
    f = unbndfun(op, MStruct(domain = dom))
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals - fExact
    @test norm(err, Inf) < 1e1 * eps() * vsm(f)

    op = x -> (1 - exp(-x)) / x
    f = unbndfun(op, MStruct(domain = dom))
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals - fExact
    @test norm(err, Inf) < 1e1 * eps() * vsm(f)

    op = x -> 1 / x
    f = unbndfun(op, MStruct(domain = dom))
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals - fExact
    @test norm(err, Inf) < 1e1 * eps() * vsm(f)

    # Blow-up function:
    op = x -> x * (5 + exp(-x^3))
    f = unbndfun(op, MStruct(domain = dom, exponents = [0, 1]), singPref)
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals - fExact
    @test norm(err, Inf) < 1e2 * eps() * vsm(f)

    ## Functions on [-inf b]:

    # Set the domain:
    dom = [-Inf, -3 * pi]
    domCheck = [-1e6, -3 * pi]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    op = x -> exp(x)
    f = unbndfun(op, MStruct(domain = dom))
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals - fExact
    @test norm(err, Inf) < 1e1 * eps() * vsm(f)

    op = x -> x * exp(x)
    f = unbndfun(op, MStruct(domain = dom))
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals - fExact
    @test norm(err, Inf) < 1e1 * eps() * vsm(f)

    op = x -> (1 - exp(x)) / x
    f = unbndfun(op, MStruct(domain = dom))
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals - fExact
    @test norm(err, Inf) < 1e1 * eps() * vsm(f)

    op = x -> 1 / x
    f = unbndfun(op, MStruct(domain = dom))
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals - fExact
    @test norm(err, Inf) < 1e1 * eps() * vsm(f)

    # Blow-up function:
    op = x -> x * (5 + exp(x^3)) / (dom[2] - x)
    f = unbndfun(op, MStruct(domain = dom, exponents = [0, -1]), singPref)
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals - fExact
    @test norm(err, Inf) < 1e1 * eps() * vsm(f)

    # Array-valued function:
    op = x -> [exp(x), x * exp(x), (1 - exp(x)) / x]
    f = unbndfun(op, MStruct(domain = dom))
    fVals = feval(f, x)
    fExact = [exp.(x) x .* exp.(x) (1 .- exp.(x)) ./ x]
    err = fVals - fExact
    @test mnorm(err, Inf) < 1e2 * eps() * vsm(f)

    ## MISC:

    id = try
        unbndfun(x -> exp(-x^2), MStruct(domain = [0, 1]))
        ""
    catch ME
        ME isa ChebfunError ? ME.identifier : ""
    end
    @test id == "CHEBFUN:UNBNDFUN:unbndfun:boundedDomain"
end
