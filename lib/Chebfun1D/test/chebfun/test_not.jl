# Port of tests/chebfun/test_not.m
# (MATLAB ~f is `!f` (= not(f)).)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using ChebfunCore: roots, not

@testset "chebfun/not" begin
    pref = chebfunpref()

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    # Check a few basic cases.
    f = chebfun(x -> sin(2 * x), [-1, 1], pref)
    g = not(f)
    @test vec(g.pointValues) == [0, 1, 0] && all(feval(g, x) .== 0)   # pass(1)

    f = chebfun(x -> exp(x), [-1, -0.5, 0.5, 1], pref)
    g = not(f)
    @test all(g.pointValues .== 0) && all(feval(g, x) .== 0)    # pass(2)

    f = chebfun(x -> 0 * x, [-1, -0.5, 0.5, 1], pref)
    g = not(f)
    @test all(g.pointValues .== 1) && all(feval(g, x) .== 1)    # pass(3)

    f = chebfun(x -> 0 * x + 1, [-1, -0.5, 0.5, 1], pref)
    g = not(f)
    @test all(g.pointValues .== 0) && all(feval(g, x) .== 0)    # pass(4)

    # Check complex chebfun.
    f = chebfun(x -> exp(im * x) * sin(x), [-1, -0.5, 0.5, 1], pref)
    g = not(f)
    @test vec(g.pointValues) == [0, 0, 1, 0, 0] && all(feval(g, x) .== 0)   # pass(5)

    # Check array-valued chebfun.
    f = chebfun(x -> [sin(x), exp(x)], [-1, -0.5, 0.5, 1], pref)
    g = not(f)
    @test g.pointValues == [0 0; 0 0; 1 0; 0 0; 0 0] &&
          all(feval(g, x) .== 0)                                # pass(6)

    ## Test for singular function:

    # define the domain:
    dom = [-2.0, 7.0]

    op = x -> sin(30 * x) / ((x - dom[1]) * (x - dom[2]))
    f = chebfun(op, dom, "exps", [-1, -1], "splitting", "on")
    h = !f

    # check values:

    # Generate a few random points to use as test values:
    x = (dom[2] - dom[1]) .* rand(100) .+ dom[1]

    fval = feval(h, x)
    @test !any(fval .!= 0)                                      # pass(7)

    r = roots(f)
    @test !any(h(r) .- 1 .!= 0)                                 # pass(8)

    ## Test for function defined on unbounded domain:

    # Functions on [-inf b]:

    # Set the domain:
    dom = [-Inf, 0, 3 * pi]
    domCheck = [-1e6, 3 * pi]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    # Blow-up function:
    op = x -> -0.5 + exp(x^3)
    opExact = x -> Float64(op(x) == 0)      # MATLAB not(op(x))
    f = chebfun(Any[op, 0], dom)
    g = not(f)
    gVals = feval(g, x)
    gExact = opExact.(x)
    err = gVals - gExact
    @test !any(err .!= 0) && vec(g.pointValues) == [0, 1, 0, 1]   # pass(9)
end
