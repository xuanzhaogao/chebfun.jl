# Port of tests/singfun/test_rdivide.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct
using Chebfun1D: smoothfun_constructor
include(joinpath(@__DIR__, "matlab_rand.jl"))

# Test the division of a SINGFUN F, specified by FH, by a scalar C using a grid
# of points X for testing samples.
function singfun_test_division_by_scalar(f, fh, c, x)
    g = f ./ c
    g_exact = x -> fh(x) / c
    return norm(feval(g, x) - g_exact.(x), Inf) <= 2e3 * first(get(g, :vscale)) * eps()
end

# Test the division of two SINGFUN objects F and G, specified by FH and GH,
# using a grid of points X for testing samples.
function singfun_test_divide_function_by_function(f, fh, g, gh, x)
    h = f ./ g
    h_exact = x -> fh(x) / gh(x)
    return norm(feval(h, x) - h_exact.(x), Inf) <= 1e3 * first(get(h, :vscale)) * eps()
end

@testset "singfun/rdivide" begin
    pref = chebfunpref()

    # Generate a few random points to use as test values.
    # (MATLAB: seedRNG(666); x = sort(2*rand(100, 1) - 1); later g = rand(),
    # a = randi(20), b = randi(20).)
    x = sort(2 .* SINGFUN_MATLAB_RAND[666][1:100] .- 1)

    ## Check operation in the case of empty arguments.
    f = singfun()
    data = MStruct()
    data.exponents = [-1, 0]
    g = singfun(x -> 1 / (1 + x), data)
    @test isempty(f ./ g) && isempty(g ./ f) && isempty(f ./ f)

    ## SMOOTHFUN ./ SINGFUN
    f = smoothfun_constructor(x -> 2 + sin(x))
    g = singfun(x -> cos(x))
    @test (f ./ g) isa SmoothFun && (g ./ f) isa SmoothFun

    ## Division of smooth SINGFUNs should not return a SINGFUN
    f = singfun(x -> sin(x))
    g = singfun(x -> cos(x))
    @test !((f ./ g) isa SingFun)

    ## Check division with a double.
    fh = x -> 1 / ((1 + x) * (1 - x))
    data.exponents = [-1, -1]
    f = singfun(fh, data)
    # A random double:
    g = SINGFUN_MATLAB_RAND[666][101]
    @test singfun_test_division_by_scalar(f, fh, g, x)

    ## Check reciprocal of a singfun.
    fh = x -> 0 * x + 1
    data.exponents = Float64[]
    data.singType = ["none", "none"]
    f = singfun(fh, data, pref)
    gh = x -> cos(x)
    data.exponents = Float64[]
    data.singType = ["none", "none"]
    g = singfun(gh, data, pref)
    @test singfun_test_divide_function_by_function(f, fh, g, gh, x)

    ## Check division of two singfun objects.
    fh = x -> cos(x)
    data.exponents = Float64[]
    data.singType = ["none", "none"]
    f = singfun(fh, data, pref)
    @test singfun_test_divide_function_by_function(f, fh, f, fh, x)

    fh = x -> sin(x)
    f = singfun(fh, nothing, pref)

    gh = x -> (1 + x) * (1 - x)
    g = singfun(gh, nothing, pref)
    # Remove points really close to the end points.
    @test singfun_test_divide_function_by_function(f, fh, g, gh, x[5:end-4])

    fh = x -> sin(1e2 * x)
    f = singfun(fh, nothing, pref)
    # Remove points really close to the end points.
    @test singfun_test_divide_function_by_function(f, fh, g, gh, x[5:end-4])

    ## Check that direct construction and RDIVIDE give comparable results.
    f = singfun(x -> sin(x), nothing, pref)
    g = singfun(x -> (1 + x) * (1 - x), nothing, pref)
    h1 = f ./ g
    h2 = singfun(x -> sin(x) / ((1 + x) * (1 - x)), nothing, pref)
    x = x[5:end-4] # Remove some points close to the end points.
    tol = 1e2 * max(first(get(h1, :vscale)) * eps(), first(get(h2, :vscale)) * eps())
    @test norm(feval(h1, x) - feval(h2, x), Inf) < tol

    ## Check exponents of reciprocals of singfuns.
    a = SINGFUN_MATLAB_RANDI_RDIVIDE[1]
    b = SINGFUN_MATLAB_RANDI_RDIVIDE[2]

    # flip the exponents from positive to negative
    gh = x -> ((1 + x)^a) * ((1 - x)^b)
    data.exponents = [a, b]
    data.singType = ["pole", "pole"]
    g = singfun(gh, data, pref)
    h = 1 ./ g
    @test all(h.exponents .== [-a, -b])

    # simplify / smooth out exponents when greater than or equal to 1
    gh = x -> ((1 + x)^-a) * ((1 - x)^-b)
    data.exponents = Float64[]
    data.singType = ["pole", "pole"]
    g = singfun(gh, data, pref)
    h = 1 ./ g
    if h isa SingFun
        @test all(get(h, :exponents) .< 1)
    else
        @test true
    end

    ## Check division as differentiation (CHEBFUN on an unbounded domain;
    ## needs the chebfun and unbndfun components).
    @testset "unbounded chebfun" begin
        dom = [1, Inf]
        r = chebfun(x -> x, dom)
        f = 1 ./ r
        err = diff(f) + f ./ r
        @test norm(err, Inf) < 1e3 * first(get(r, :vscale)) * eps()

        ## Check division as negative powers
        f = 1 ./ r - r .^ -1               # rdivide == power
        g = (1 ./ r) ./ r - r .^ -2        # rdivides == times
        h = 1 ./ (r .^ 2) - (1 ./ r) .^ 2  # associativity
        @test norm(f, Inf) < first(get(r, :vscale)) * eps()
        @test norm(g, Inf) < first(get(r, :vscale)) * eps()
        @test norm(h, Inf) < 1e2 * first(get(r, :vscale)) * eps()
    end

    ## Check simplification of (1+x) / sqrt(1+x) has positive exponents.
    f = singfun(x -> 1 + x)
    g = singfun(x -> sqrt(1 + x), MStruct(exponents = [0.5, 0]))
    h = f ./ g
    @test all(h.exponents .== [0.5, 0])
end
