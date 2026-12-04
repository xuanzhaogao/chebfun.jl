# Port of tests/chebfun/test_fix.m
# (Numeric MATLAB fix, also for complex numbers, is Chebfun's `fix`.)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using ChebfunCore: fix

@testset "chebfun/fix" begin
    pref = chebfunpref()

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    # Check empty case.
    @test isempty(fix(chebfun()))                               # pass(1)

    # Check "ordinary" cases.
    f = chebfun(x -> 2 * sin(x), [-1, -0.5, 0.5, 1], pref)
    g = fix(f)
    g_exact = x -> fix(2 * sin(x))
    @test norm(feval(g, x) - g_exact.(x), Inf) <= 10 * vscale(g) * eps()   # pass(2)

    f = chebfun(x -> exp(x), [-1, -0.5, 0.5, 1], pref)
    g = fix(f)
    g_exact = x -> fix(exp(x))
    @test norm(feval(g, x) - g_exact.(x), Inf) <= 10 * vscale(g) * eps()   # pass(3)

    # Check complex-valued functions.
    f2 = im * f
    g = fix(f2)
    g_exact = x -> fix(im * exp(x))
    @test norm(feval(g, x) - g_exact.(x), Inf) <= 10 * vscale(g) * eps()   # pass(4)

    f3 = f + im * f
    g = fix(f3)
    g_exact = x -> fix(exp(x) + im * exp(x))
    @test norm(feval(g, x) - g_exact.(x), Inf) <= 10 * vscale(g) * eps()   # pass(5)

    # Check array-valued function.
    f = chebfun(x -> [2 * sin(x), exp(x)], [-1, -0.5, 0.5, 1], pref)
    g = fix(f)
    g_exact = xs -> fix([2 .* sin.(xs) exp.(xs)])
    err = feval(g, x) - g_exact(x)
    @test norm(vec(err), Inf) <= 10 * vscale(g) * eps()         # pass(6)

    # (The MATLAB error-condition check is commented out in the MATLAB file.)

    # Test for function defined on unbounded domain:

    # Functions on [-inf b]:

    # Set the domain:
    dom = [-Inf, -3 * pi]
    domCheck = [-1e6, -3 * pi]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    op = x -> x * exp(x)
    f = chebfun(op, dom)
    fVals = feval(f, x)
    opExact = x -> fix(op(x))
    fExact = opExact.(x)
    err = fVals - fExact
    @test norm(err, Inf) < eps() * vscale(f)                    # pass(7)
end
