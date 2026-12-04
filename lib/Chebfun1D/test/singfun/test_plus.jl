# Port of tests/singfun/test_plus.m
# (This has been adapted from bndfun test for plus.)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct, with_warnings_off
using Chebfun1D: smoothfun_constructor
include(joinpath(@__DIR__, "matlab_rand.jl"))

# Test the addition of a SINGFUN F, specified by FH, to a scalar C using a grid
# of points X in [-1, 1] for testing samples.
function singfun_test_add_function_to_scalar(f, fh, c, x)
    g1 = f + c
    g2 = c + f
    result1 = isequal(g1, g2)
    g_exact = x -> fh(x) + c
    result2 = norm(feval(g1, x) - g_exact.(x), Inf) < 1e3 * eps()
    return [result1, result2]
end

# Test the addition of two SINGFUN objects F and G, specified by FH and GH,
# using a grid of points X in [-1, 1] for testing samples.
function singfun_test_add_function_to_function(f, fh, g, gh, x)
    h1 = f + g
    h2 = g + f
    result1 = isequal(h1, h2)
    h_exact = x -> fh(x) + gh(x)
    result2 = norm(feval(h1, x) - h_exact.(x), Inf) <= 2e3 * eps()
    return [result1, result2]
end

@testset "singfun/plus" begin
    pref = chebfunpref()

    # Generate a few random points to use as test values.
    # (MATLAB: seedRNG(666); x = 2*rand(100, 1) - 1.)
    x = 2 .* SINGFUN_MATLAB_RAND[666][1:100] .- 1

    # A random number to use as an arbitrary additive constant.
    alpha = -0.194758928283640 + 0.075474485412665im

    ## Check operation in the case of empty arguments.
    f = singfun()
    data = MStruct()
    data.exponents = [-1, 0]
    g = singfun(x -> 1 / (1 + x), data, pref)
    @test isempty(f + f) && isempty(f + g) && isempty(g + f)

    # Addition of smooth SINGFUNs should not return a SINGFUN
    f = singfun(x -> sin(x))
    g = singfun(x -> cos(x))
    @test !(f + g isa SingFun)

    # SMOOTHFUN + SINGFUN
    f = smoothfun_constructor(x -> sin(x))
    g = singfun(x -> cos(x))
    @test (f + g) isa SmoothFun && (g + f) isa SmoothFun

    ## Check addition with scalars.
    fh = x -> 1 / ((1 + x) * (1 - x))
    data.exponents = [-1, -1]
    f = singfun(fh, data, pref)
    res = singfun_test_add_function_to_scalar(f, fh, alpha, x)
    @test res[1]
    @test res[2]

    ## Check addition of two singfun objects.
    fh = x -> 0.0
    data.exponents = Float64[]
    data.singType = ["none", "none"]
    f = singfun(fh, data, pref)
    res = singfun_test_add_function_to_function(f, fh, f, fh, x)
    @test res[1]
    @test res[2]

    fh = x -> sin(pi * x) / (1 - x)
    f = singfun(fh, nothing, pref)

    gh = x -> cos(pi * x) / (1 - x)
    g = singfun(gh, nothing, pref)
    res = singfun_test_add_function_to_function(f, fh, g, gh, x)
    @test res[1]
    @test res[2]

    gh = x -> cos(1e2 * x)
    g = singfun(gh, nothing, pref)
    res = singfun_test_add_function_to_function(f, fh, g, gh, x)
    @test res[1]
    @test res[2]

    gh = t -> sinh(t * exp(2 * pi * 1im / 6))
    g = singfun(gh, nothing, pref)
    res = singfun_test_add_function_to_function(f, fh, g, gh, x)
    @test res[1]
    @test res[2]

    ## Check that direct construction and PLUS give comparable results.
    f = singfun(x -> x, nothing, pref)
    g = singfun(x -> cos(x) - 1, nothing, pref)
    h1 = f + g
    h2 = singfun(x -> x + cos(x) - 1, nothing, pref)
    tol = 10 * max(first(get(h1, :vscale)) * eps(), first(get(h2, :vscale)) * eps())
    @test norm(feval(h1, x) - feval(h2, x), Inf) < tol

    # Check that plus handles "small" results appropriately in the case of a
    # non-integer exponent difference.
    with_warnings_off("CHEBFUN:SINGFUN:plus:exponentDiff") do
        pref_fixed = chebfunpref(pref)
        pref_fixed.fixedLength = 256
        op = x -> ((x + 1) / 2)^pi
        data.exponents = [pi - 3, 0]
        f = singfun(op, data, pref)
        g = singfun(op, nothing, pref_fixed)
        h = f - g
        @test get(h, :ishappy) && (length(h) < 1024)
    end
end
