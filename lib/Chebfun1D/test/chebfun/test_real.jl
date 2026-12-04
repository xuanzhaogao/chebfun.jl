# Port of tests/chebfun/test_real.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions

@testset "chebfun/real" begin
    # Get preferences.
    pref = chebfunpref()
    pref.splitting = true

    # Generate a few random points in [-1 1] to use as test values.
    Random.seed!(7681)
    xr = 2 .* rand(1000) .- 1

    # Run a few straightforward tests.
    f = chebfun()
    @test isempty(real(f))                                      # pass(1)

    f = chebfun(x -> exp(im * x) * abs(x - 0.1), [-1, 1], pref)
    ref = real(f)
    ref_exact = x -> cos(x) * abs(x - 0.1)
    err = feval(ref, xr) - ref_exact.(xr)
    @test isreal(ref) && (norm(vec(err), Inf) < 1e2 * vscale(ref) * eps())   # pass(2)

    f = chebfun(x -> [exp(im * x) * abs(x - 0.1), im * exp(-im * x) * cos(x)], [-1, 1], pref)
    ref = real(f)
    ref_exact = xs -> [(cos.(xs) .* abs.(xs .- 0.1)) (sin.(xs) .* cos.(xs))]
    err = feval(ref, xr) - ref_exact(xr)
    @test isreal(ref) && (norm(vec(err), Inf) < 1e3 * vscale(ref) * eps())   # pass(3)

    f = chebfun(x -> im * cos(x) * abs(x - 0.1), [-1, 1], pref)
    ref = real(f)
    @test iszero(ref)                                           # pass(4)

    ## Test on singular function:
    dom = [-2.0, 7.0]
    pow = -1.64
    f = chebfun(x -> (x - dom[1])^pow, dom, "exps", [pow, 0], "splitting", "on")
    @test isequal(real(f), f)                                   # pass(5)

    ## Test on function defined on unbounded domain:

    # Functions on [-inf b]:

    # Set the domain:
    dom = [-Inf, -3 * pi]
    domCheck = [-1e6, -3 * pi]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    # Array-valued function:
    op = x -> x * exp(x) + im * (1 - exp(x)) / x
    opg = x -> x * exp(x)
    f = chebfun(op, dom)
    g = real(f)
    gVals = feval(g, x)
    gExact = opg.(x)
    err = gVals - gExact
    @test norm(err, Inf) < eps() * vscale(f)                    # pass(6)
end
