# Port of tests/singfun/test_cumsum.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct
using Chebfun1D: fdpow
include(joinpath(@__DIR__, "matlab_rand.jl"))

@testset "singfun/cumsum" begin
    pref = chebfunpref()

    # Generate a few random points to use as test values.
    # (MATLAB: seedRNG(6178); x = 2*(1-10^(-D))*rand(100, 1) - (1-10^(-D)).)
    D = 2
    x = 2 * (1 - fdpow(10.0, -D)) .* SINGFUN_MATLAB_RAND[6178][1:100] .- (1 - fdpow(10.0, -D))

    # The order of the exponents:
    a = 0.64
    b = -0.64
    c = 1.28
    d = -1.28

    ## Tests with exact solution:
    data = MStruct()

    # fractional pole with order > -1 at the left endpoint:
    data.exponents = [b, 0]
    data.singType = ["sing", "none"]
    f = singfun(x -> (1 + x)^b, data, pref)
    g = cumsum(f)
    vals_g = feval(g, x)
    g_exact = x -> (1 + x)^(b + 1) / (b + 1)
    vals_exact = g_exact.(x)
    err = vals_g - vals_exact
    @test norm(err, Inf) < 1e1 * eps() * norm(vals_exact, Inf)

    # fractional pole with order < -1 at the right endpoint:
    data.exponents = [0, d]
    data.singType = ["none", "sing"]
    f = singfun(x -> (1 - x)^d, data, pref)
    g = cumsum(f)
    vals_g = feval(g, x)
    g_exact = x -> -(1 - x)^(d + 1) / (d + 1) + 2^(d + 1) / (d + 1)
    vals_exact = g_exact.(x)
    err = vals_g - vals_exact
    @test norm(err, Inf) < 1e3 * eps() * norm(vals_exact, Inf)

    # fractional root at the left endpoint:
    data.exponents = [a, 0]
    data.singType = ["root", "none"]
    f = singfun(x -> (1 + x)^a, data, pref)
    g = cumsum(f)
    vals_g = feval(g, x)
    # (The tolerance is one eps: evaluate the exact solution with MATLAB's
    # power function `fdpow`, Julia's `^` differs in the last bit.)
    g_exact = x -> fdpow(1 + x, a + 1) / (a + 1)
    vals_exact = g_exact.(x)
    err = vals_g - vals_exact
    @test norm(err, Inf) < eps() * norm(vals_exact, Inf)

    # Integer pole:
    data.exponents = [0, -4]
    data.singType = ["none", "pole"]
    f = singfun(x -> (1 - x)^(-4), data, pref)
    g = cumsum(f)
    vals_g = feval(g, x)
    g_exact = x -> (1 - x)^(-3) / 3 - 2.0^(-3) / 3
    vals_exact = g_exact.(x)
    err = vals_g - vals_exact
    @test norm(err, Inf) < 1e2 * eps() * norm(vals_exact, Inf)

    ## Tests without closed form solution:

    dom = [-1 + 10.0^(-D), 1]
    scl = (dom[2] - dom[1]) / 2

    # Fractional pole at the left endpoint:
    # Integrate first, then restrict:
    data.exponents = [b, 0]
    data.singType = ["sing", "none"]
    f = singfun(x -> cos(x^2 + 3) * ((1 + x)^b), data, pref)
    u = cumsum(f)
    g = restrict(u, dom)

    # Restrict first, then integrate:
    v = restrict(f, dom)
    h = scl * cumsum(v)
    h = h - feval(h, 1) + feval(u, 1)

    vals_g = feval(g, x)
    vals_exact = feval(h, x)
    err = norm(vals_g - vals_exact, Inf)
    tol = 1e4 * eps() * norm(vals_exact, Inf)
    @test err < tol

    # fractional root at the left endpoint:
    dom = [-1 + 10.0^(-D), 1]
    scl = (dom[2] - dom[1]) / 2

    # Integrate first, then restrict:
    data.exponents = [c, 0]
    data.singType = ["root", "none"]
    f = singfun(x -> cos(sin(x)) * (1 + x)^c, data, pref)
    u = cumsum(f)
    g = restrict(u, dom)

    # Restrict first, then integrate:
    v = restrict(f, dom)
    h = scl * cumsum(v)
    h = h - feval(h, 1) + feval(u, 1)

    vals_g = feval(g, x)
    vals_exact = feval(h, x)
    err = vals_g - vals_exact
    @test norm(err, Inf) < 1e2 * eps() * norm(vals_exact, Inf)

    # (Integer pole at the right endpoint: commented out in the MATLAB test,
    # it needs a representation of log.)
end
