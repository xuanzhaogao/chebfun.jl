# Port of tests/chebfun/test_floor.m
# (MATLAB floor of a complex number floors the real and imaginary parts:
# `cfloor` in the exact values.)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions

@testset "chebfun/floor" begin
    pref = chebfunpref()

    cfloor(z::Real) = floor(z)
    cfloor(z::Complex) = complex(floor(real(z)), floor(imag(z)))

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    # Check empty case.
    @test isempty(floor(chebfun()))                             # pass(1)

    # Check "ordinary" cases.
    f = chebfun(x -> sin(x), [-1, -0.5, 0.5, 1], pref)
    g = floor(f)
    g_exact = x -> sign(x) / 2 - 1 / 2
    @test norm(feval(g, x) - g_exact.(x), Inf) <= 10 * vscale(g) * eps()   # pass(2)

    f = chebfun(x -> exp(x), [-1, -0.5, 0.5, 1], pref)
    g = floor(f)
    g_exact = x -> floor(exp(x))
    @test norm(feval(g, x) - g_exact.(x), Inf) <= 10 * vscale(g) * eps()   # pass(3)

    # Check complex-valued functions.
    f2 = im * f
    g = floor(f2)
    g_exact = x -> cfloor(im * exp(x))
    @test norm(feval(g, x) - g_exact.(x), Inf) <= 10 * vscale(g) * eps()   # pass(4)

    f3 = f + im * f
    g = floor(f3)
    g_exact = x -> cfloor(exp(x) + im * exp(x))
    @test norm(feval(g, x) - g_exact.(x), Inf) <= 10 * vscale(g) * eps()   # pass(5)

    # Check array-valued function.
    f = chebfun(x -> [sin(x), exp(x)], [-1, -0.5, 0.5, 1], pref)
    g = floor(f)
    g_exact = xs -> floor.([sin.(xs) exp.(xs)])
    err = feval(g, x) - g_exact(x)
    @test norm(vec(err), Inf) <= 10 * vscale(g) * eps()         # pass(6)

    # (The MATLAB error-condition check is commented out in the MATLAB file.)

    # Test for function defined on unbounded domain:

    # Functions on [a inf]:

    # Set the domain:
    dom = [1, Inf]
    domCheck = [1, 1e2]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    op = x -> 1 / x^3
    f = chebfun(op, dom)
    g = floor(f)
    opExact = x -> floor(op(x))
    fVals = feval(g, x)
    fExact = opExact.(x)
    err = norm(fVals - fExact, Inf)
    tol = 1e2 * eps() * vscale(f)
    @test err < tol                                             # pass(7)
end
