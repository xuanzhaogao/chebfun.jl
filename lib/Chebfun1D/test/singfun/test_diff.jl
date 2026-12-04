# Port of tests/singfun/test_diff.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct
using Chebfun1D: fdpow
include(joinpath(@__DIR__, "matlab_rand.jl"))

@testset "singfun/diff" begin
    pref = chebfunpref()

    # Generate a few random points to use as test values.
    # (MATLAB: seedRNG(6178); x = 2*(1-10^(-d))*rand(100, 1) - (1-10^(-d)).)
    d = 2
    x = 2 * (1 - fdpow(10.0, -d)) .* SINGFUN_MATLAB_RAND[6178][1:100] .- (1 - fdpow(10.0, -d))

    # The order of the exponents:
    a = 0.56
    b = -0.56
    c = 1.28
    d = -1.28

    # Check for empty cases
    f = singfun()
    @test isempty(diff(f))

    # Return type should not be a SINGFUN when a smooth function is
    # differentiated.
    f = singfun(x -> sin(x))
    g = diff(f)
    @test !(g isa SingFun)

    ## Spot-check derivatives for a couple of functions.
    data = MStruct()

    # fractional root at the left endpoint
    data.exponents = [a, 0]
    data.singType = ["root", "none"]
    f = singfun(x -> (1 + x)^a * exp(x), data, pref)
    df = diff(f)
    vals_df = feval(df, x)
    df_exact = x -> (1 + x)^(a - 1) * (a + 1 + x) * exp(x)
    vals_exact = df_exact.(x)
    err = vals_df - vals_exact
    @test norm(err, Inf) < 1e2 * eps() * norm(vals_exact, Inf)

    # fractional pole at the left endpoint
    data.exponents = [d, 0]
    data.singType = ["sing", "none"]
    f = singfun(x -> (1 + x)^d * sin(x), data, pref)
    df = diff(f)
    vals_df = feval(df, x)
    df_exact = x -> (1 + x)^(d - 1) * (d * sin(x) + (1 + x) * cos(x))
    vals_exact = df_exact.(x)
    err = vals_df - vals_exact
    @test norm(err, Inf) < 1e2 * eps() * norm(vals_exact, Inf)

    # fractional root at the right endpoint
    data.exponents = [0, c]
    data.singType = ["none", "root"]
    f = singfun(x -> (1 - x)^c * cos(x), data, pref)
    df = diff(f)
    vals_df = feval(df, x)
    df_exact = x -> -(1 - x)^(c - 1) * (c * cos(x) + (1 - x) * sin(x))
    vals_exact = df_exact.(x)
    err = vals_df - vals_exact
    @test norm(err, Inf) < 1e2 * eps() * norm(vals_exact, Inf)

    # fractional pole at the right endpoint
    data.exponents = [0, b]
    data.singType = ["none", "sing"]
    f = singfun(x -> (1 - x)^b * (x^5), data, pref)
    df = diff(f)
    vals_df = feval(df, x)
    df_exact = x -> (1 - x)^(b - 1) * (5 - 5 * x - b * x) * (x^4)
    vals_exact = df_exact.(x)
    err = vals_df - vals_exact
    @test norm(err, Inf) < 1e2 * eps() * norm(vals_exact, Inf)

    # a combination of fractional pole and fractional root
    data.exponents = [b, c]
    data.singType = ["sing", "root"]
    f = singfun(x -> (1 + x)^b * sin(x) * (1 - x)^c, data, pref)
    df = diff(f)
    vals_df = feval(df, x)
    df_exact = x -> cos(x) * (1 - x)^c * (x + 1)^b +
                    b * sin(x) * (1 - x)^c * (x + 1)^(b - 1) -
                    c * sin(x) * (1 - x)^(c - 1) * (x + 1)^b
    vals_exact = df_exact.(x)
    err = vals_df - vals_exact
    @test norm(err, Inf) < 1e2 * eps() * norm(vals_exact, Inf)

    ## Verify that calling diff() gives the reasonably accurate answer as
    ## direct construction.
    data.exponents = [b, b]
    data.singType = ["sing", "sing"]
    f = singfun(x -> (1 + x)^b * sin(2 * x) * (1 - x)^b, data, pref)
    df = diff(f)
    vals_df = feval(df, x)
    data.exponents = [(b - 1), (b - 1)]
    data.singType = ["sing", "sing"]
    df_exact = singfun(x -> -2 * (1 - x)^(b - 1) * (x + 1)^(b - 1) *
                            (x^2 * cos(2 * x) - cos(2 * x) + b * x * sin(2 * x)), data, pref)
    vals_exact = feval(df_exact, x)
    err = vals_df - vals_exact
    @test norm(err, Inf) < 20 * eps() * norm(vals_exact, Inf)

    ## Check higher-order derivatives.
    data.exponents = [a, b]
    data.singType = ["root", "sing"]
    f = singfun(x -> (1 + x)^a * sin(x) * (1 - x)^b, data, pref)
    df2 = diff(f, 2)
    vals_df2 = feval(df2, x)
    df2_exact = x -> 2 * a * cos(x) * (1 - x)^b * (x + 1)^(a - 1) -
                     sin(x) * (1 - x)^b * (x + 1)^a - 2 * b * cos(x) * (1 - x)^(b - 1) * (x + 1)^a +
                     a * sin(x) * (a - 1) * (1 - x)^b * (x + 1)^(a - 2) -
                     2 * a * b * sin(x) * (1 - x)^(b - 1) * (x + 1)^(a - 1) +
                     b * sin(x) * (b - 1) * (1 - x)^(b - 2) * (x + 1)^a
    vals_exact = df2_exact.(x)
    err = vals_df2 - vals_exact
    @test norm(err, Inf) < 1e2 * eps() * norm(vals_exact, Inf)
end
