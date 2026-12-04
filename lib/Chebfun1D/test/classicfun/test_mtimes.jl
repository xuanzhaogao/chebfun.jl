# Port of tests/classicfun/test_mtimes.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct, feval, mnorm
using Base: get
using Chebfun1D: unbndfun

@testset "classicfun/mtimes" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))
    errinfo = function (fn)
        try
            fn()
            return ("", "")
        catch ME
            return ME isa ChebfunError ? (ME.identifier, ME.message) : ("", sprint(showerror, ME))
        end
    end

    # Set a domain for BNDFUN.
    data = MStruct(domain = [-2.0, 7.0])

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = (data.domain[2] - data.domain[1]) .* rand(1000) .+ data.domain[1]

    # A random number to use as an arbitrary scalar multiplier.
    alpha = randn() + im * randn()

    # Check operation in the face of empty BNDFUN.
    f = bndfun(x -> sin(x), data, pref)
    g = bndfun()
    @test isempty(f * Float64[]) && isempty(Float64[] * f) && isempty(2 * g) && isempty(g * 2)

    # Check operation for scalar BNDFUN objects.
    f = bndfun(x -> sin(x), data, pref)
    g1 = alpha * f
    g2 = f * alpha
    @test isequal(g1, g2)
    g_exact = x -> alpha * sin(x)
    @test norm(feval(g1, x) - g_exact.(x), Inf) < 10 * vsm(g1) * eps()

    g = 0 * f
    @test all(feval(g, x) .== 0)

    # Check operation for array-valued BNDFUN objects.
    f = bndfun(x -> [sin(x), cos(x), exp(x)], data, pref)
    g1 = alpha * f
    g2 = f * alpha
    @test isequal(g1, g2)
    g_exact = x -> alpha .* [sin.(x) cos.(x) exp.(x)]
    err = abs.(feval(g1, x) - g_exact(x))
    @test maximum(err) < 10 * vsm(g1) * eps()

    g = 0 * f
    @test all(feval(g, x) .== zeros(length(x), 3))

    A = randn(3, 3)
    g = f * A
    g_exact = x -> [sin.(x) cos.(x) exp.(x)] * A
    err = abs.(feval(g, x) - g_exact(x))
    @test maximum(err) < 10 * vsm(g) * eps()

    # Verify error handling and corner cases.

    # Multiply non-scalar double and fun.
    f = bndfun(x -> exp(x), data)
    id, msg = errinfo(() -> [1 2 3] * f)
    @test id == "CHEBFUN:CLASSICFUN:mtimes:size" && msg == "Inner matrix dimensions must agree."

    # Multiply fun and non-scalar double with mismatching dimensions.
    f = bndfun(x -> [sin(x), cos(x)], data)
    id, msg = errinfo(() -> f * [1; 2; 3])
    @test id == "CHEBFUN:CHEBTECH:mtimes:size2" && msg == "Inner matrix dimensions must agree."

    # Using * for multiplication of two fun objects.
    g = bndfun(x -> x, data)
    id, msg = errinfo(() -> f * g)
    @test msg == "Use .* to multiply CLASSICFUN objects."

    # Using * to multiply a fun and something else.
    id, msg = errinfo(() -> f * UInt8(128))
    @test msg == "mtimes does not know how to multiply a CLASSICFUN and a uint8."

    ## Tests for UNBNDFUN:

    # Functions on [-inf b]:

    # Set the domain:
    data.domain = [-Inf, -3 * pi]
    domCheck = [-1e6, -3 * pi]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    # Array-valued function:
    op = x -> [exp(x), x * exp(x), (1 - exp(x)) / x]
    f = unbndfun(op, data)
    g = f * A
    gVals = feval(g, x)

    gExact = [exp.(x) x .* exp.(x) (1 .- exp.(x)) ./ x] * A
    err = gVals - gExact
    @test mnorm(err, Inf) < 1e2 * eps() * vsm(g)
end
