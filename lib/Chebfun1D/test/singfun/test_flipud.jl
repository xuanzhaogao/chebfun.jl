# Port of tests/singfun/test_flipud.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct
using Chebfun1D: fdpow
include(joinpath(@__DIR__, "matlab_rand.jl"))

@testset "singfun/flipud" begin
    pref = chebfunpref()

    # Generate a few random points to use as test values.
    # (MATLAB: seedRNG(6178); x = 2*(1-10^(-d))*rand(100, 1) - (1-10^(-d)).)
    d = 10
    x = 2 * (1 - fdpow(10.0, -d)) .* SINGFUN_MATLAB_RAND[6178][1:100] .- (1 - fdpow(10.0, -d))

    # The order of the exponents:
    a = 0.64
    b = -0.64
    c = 1.28
    d = -1.28

    data = MStruct()

    # fractional root at the left endpoint
    data.exponents = [a, 0]
    data.singType = ["root", "none"]
    f = singfun(x -> (1 + x)^a * exp(x), data, pref)
    g = flipud(f)
    vals_df = feval(g, x)
    flip_exact = x -> (1 - x)^a * exp(-x)
    vals_exact = flip_exact.(x)
    err = vals_df - vals_exact
    @test norm(err, Inf) < 1e1 * eps() * norm(vals_exact, Inf)

    # fractional pole at the left endpoint
    data.exponents = [d, 0]
    data.singType = ["sing", "none"]
    f = singfun(x -> (1 + x)^d * sin(x), data, pref)
    g = flipud(f)
    vals_df = feval(g, x)
    flip_exact = x -> -(1 - x)^d * sin(x)
    vals_exact = flip_exact.(x)
    err = vals_df - vals_exact
    @test norm(err, Inf) < 10 * eps() * norm(vals_exact, Inf)

    # fractional root at the right endpoint
    data.exponents = [0, c]
    data.singType = ["none", "root"]
    f = singfun(x -> (1 - x)^c * cos(x), data, pref)
    g = flipud(f)
    vals_df = feval(g, x)
    flip_exact = x -> (1 + x)^c * cos(x)
    vals_exact = flip_exact.(x)
    err = vals_df - vals_exact
    @test norm(err, Inf) < 1e1 * eps() * norm(vals_exact, Inf)

    # fractional pole at the right endpoint
    data.exponents = [0, b]
    data.singType = ["none", "sing"]
    f = singfun(x -> (1 - x)^b * (x^5), data, pref)
    g = flipud(f)
    vals_df = feval(g, x)
    flip_exact = x -> -(1 + x)^b * (x^5)
    vals_exact = flip_exact.(x)
    err = vals_df - vals_exact
    @test norm(err, Inf) < 1e1 * eps() * norm(vals_exact, Inf)

    # a combination of fractional pole and fractional root
    data.exponents = [b, c]
    data.singType = ["sing", "root"]
    f = singfun(x -> (1 + x)^b * sin(x) * (1 - x)^c, data, pref)
    g = flipud(f)
    vals_df = feval(g, x)
    flip_exact = x -> -(1 - x)^b * sin(x) * (1 + x)^c
    vals_exact = flip_exact.(x)
    err = vals_df - vals_exact
    @test norm(err, Inf) < 1e1 * eps() * norm(vals_exact, Inf)

    ## Verify that calling flipud() gives the reasonably accurate answer as
    ## direct construction.
    data.exponents = [b, b]
    data.singType = ["sing", "sing"]
    f = singfun(x -> (1 + x)^b * sin(2 * x) * (1 - x)^b, data, pref)
    g = flipud(f)
    vals_df = feval(g, x)
    flip_exact = x -> -(1 - x)^b * sin(2 * x) * (1 + x)^b
    vals_exact = flip_exact.(x)
    err = vals_df - vals_exact
    @test norm(err, Inf) < 1e1 * eps() * norm(vals_exact, Inf)

    ## Check higher-order derivatives.
    data.exponents = [a, b]
    data.singType = ["root", "sing"]
    f = singfun(x -> (1 + x)^a * sin(x) * (1 - x)^b, data, pref)
    df2 = flipud(f)
    vals_df2 = feval(df2, x)
    df2_exact = x -> -(1 - x)^a * sin(x) * (1 + x)^b
    vals_exact = df2_exact.(x)
    err = vals_df2 - vals_exact
    @test norm(err, Inf) < 5 * eps() * norm(vals_exact, Inf)
end
