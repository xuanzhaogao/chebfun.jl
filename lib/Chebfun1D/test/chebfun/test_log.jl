# Port of tests/chebfun/test_log.m
# (Each chebfun function is paired with the numeric function giving the exact
# values; MATLAB's reallog of a positive number is log.)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using Chebfun1D: reallog

@testset "chebfun/log" begin
    # Get preferences.
    pref = chebfunpref()
    pref.splitting = true

    # Generate a few random points in [-1 1] to use as test values.
    Random.seed!(7681)
    xr = 2 .* rand(1000) .- 1

    # List of functions to test: (chebfun function, exact numeric function).
    logFunctions = ((log, log), (log10, log10), (log1p, log1p), (log2, log2),
                    (reallog, log))

    # Function with which we will be composing.
    base_op = x -> 2 + sign(x - 0.1) * abs(x + 0.2) * sin(3 * x)
    f = chebfun(base_op, [-1, -0.2, 0.1, 1], pref)

    # Do the tests.
    for (log_op, log_num) in logFunctions
        g_exact = x -> log_num(base_op(x))
        g = log_op(f, pref)
        err = feval(g, xr) - g_exact.(xr)
        @test norm(err, Inf) < 1e2 * vscale(g) * eps()
    end

    f = chebfun(ComplexF64, x -> complex(0.75 + x / 16, 0.0), [-1, 1])
    @test isreal(f)
    @test abs(reallog(f)(0.25) - log(0.75 + 0.25 / 16)) < 10eps()
    @test eltype(pointvalues(f)) === ComplexF64
    @test eltype(coefficients(f, 1)) === ComplexF64
end
