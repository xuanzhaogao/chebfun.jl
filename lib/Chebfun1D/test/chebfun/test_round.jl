# Port of tests/chebfun/test_round.m
# (Numeric MATLAB round (ties away from zero, also for complex numbers) is
# mround.)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using ChebfunCore: mround

@testset "chebfun/round" begin
    pref = chebfunpref()

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    # Check empty case.
    @test isempty(round(chebfun()))                             # pass(1)

    # Check "ordinary" cases.
    f = chebfun(x -> sin(x), [-1, -0.5, 0.5, 1], pref)
    g = round(f)
    g_exact = x -> mround(sin(x))
    @test norm(feval(g, x) - g_exact.(x), Inf) <= 10 * vscale(g) * eps()   # pass(2)

    f = chebfun(x -> exp(x), [-1, -0.5, 0.5, 1], pref)
    g = round(f)
    g_exact = x -> mround(exp(x))
    @test norm(feval(g, x) - g_exact.(x), Inf) <= 10 * vscale(g) * eps()   # pass(3)

    # Check complex-valued functions.
    f2 = im * f
    g = round(f2)
    g_exact = x -> mround(im * exp(x))
    @test norm(feval(g, x) - g_exact.(x), Inf) <= 10 * vscale(g) * eps()   # pass(4)

    f3 = f + im * f
    g = round(f3)
    g_exact = x -> mround(exp(x) + im * exp(x))
    @test norm(feval(g, x) - g_exact.(x), Inf) <= 10 * vscale(g) * eps()   # pass(5)

    # Check array-valued function.
    f = chebfun(x -> [sin(x), exp(x)], [-1, -0.5, 0.5, 1], pref)
    g = round(f)
    g_exact = xs -> mround([sin.(xs) exp.(xs)])
    err = feval(g, x) - g_exact(x)
    @test norm(vec(err), Inf) <= 10 * vscale(g) * eps()         # pass(6)

    # (The MATLAB error-condition check is commented out in the MATLAB file.)
end
