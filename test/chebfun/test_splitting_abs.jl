# Port of tests/chebfun/test_splitting_abs.m
# Test file for 'splitting on' functionality with functions involving abs().
using Chebfun, Test, LinearAlgebra, Random, SpecialFunctions
using Chebfun: linspace
using Statistics: mean

@testset "chebfun/splitting_abs" begin

    # MATLAB sin(+-Inf) = NaN (Julia's sin throws a DomainError); the
    # constructor samples ops at +-Inf on unbounded domains.
    sinInf(x) = isinf(x) ? NaN : sin(x)
    pref = chebfunpref()

    Random.seed!(6178)
    pref.splitting = true

    # Some basic test functions:
    FF = (abs, x -> abs(x)^5, x -> abs(sin(10 * x)), x -> abs(sin(30 * x)))

    for F in FF
        # Test on [-1 1]:
        f = chebfun(F, [-1, 1], pref)
        xx = linspace(-1, 1, 100)

        err = norm(feval(f, xx) - F.(xx), Inf)
        @test err < 50 * eps()                                  # pass(j, k+1)
        @test err < 1000 * pref.chebfuneps                      # pass(j, k+2)
    end

    ## Test on singular function:

    # define the domain:
    dom = [-1.0, 1.0]
    domCheck = [dom[1] + 0.1, dom[2] - 0.1]

    pow1 = -0.5
    pow2 = -0.2
    op = x -> abs(cos(25 * x) * ((x - dom[1])^pow1) * ((dom[2] - x)^pow2))
    f = chebfun(op, dom, "exps", [pow1, pow2], "splitting", "on")

    # check values:

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    vals_f = feval(f, x)
    vals_check = op.(x)
    err = vals_f - vals_check

    @test norm(err .- mean(err), Inf) < 1e6 * eps() * norm(vals_check, Inf)   # pass(j+1)

    ## Tests for function defined on unbounded domain:

    # Functions on [a inf]:
    dom = [0, Inf]
    domCheck = [0, 100]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    op = x -> 0.75 + sinInf(10 * x) / exp(x)
    opAbs = x -> abs(0.75 + sin(10 * x) / exp(x))
    f = chebfun(op, dom, "splitting", "on")
    g = abs(f)
    gVals = feval(g, x)
    gExact = opAbs.(x)
    err = gVals - gExact
    @test norm(err, Inf) < 1e6 * eps() * vscale(g)              # pass(j+2)

    ##

    # Valid options for 'splitting' are 'on' or 'off'.
    # The following should fail. See #2461.
    @test_throws Exception chebfun(op, dom, "splitting", 1)     # pass(end+1)
end
