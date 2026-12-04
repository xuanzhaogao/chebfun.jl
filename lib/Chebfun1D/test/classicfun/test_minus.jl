# Port of tests/classicfun/test_minus.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using ChebfunCore: MStruct, feval, msqrt, mnorm
using Base: get
using Chebfun1D: unbndfun

@testset "classicfun/minus" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))
    opv = (op, x) -> (M = ChebfunCore.evalop(op, collect(Float64, vec(x))); size(M, 2) == 1 ? vec(M) : M)

    # Test the subtraction of a BNDFUN F, specified by F_OP, to and from a
    # scalar ALPHA using a grid of points X in [a  b] for testing samples.
    test_sub_function_and_scalar = function (f, f_op, alpha, x)
        local g1, g2, r1, r2
        g1 = f - alpha
        g2 = alpha - f
        r1 = isequal(g1, -g2)
        r2 = mnorm(feval(g1, x) - (opv(f_op, x) .- alpha), Inf) < 10 * vsm(f) * eps()
        return [r1, r2]
    end

    # Test the subtraction of two BNDFUN objects F and G, specified by F_OP and
    # G_OP, using a grid of points X in [-1  1] for testing samples.
    test_sub_function_and_function = function (f, f_op, g, g_op, x)
        local h1, h2, r1, r2
        h1 = f - g
        h2 = g - f
        r1 = isequal(h1, -h2)
        r2 = mnorm(feval(h1, x) - (opv(f_op, x) - opv(g_op, x)), Inf) <= 100 * vsm(h1) * eps()
        return [r1, r2]
    end

    # Set a domain for BNDFUN.
    data = MStruct(domain = [-2.0, 7.0])

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = (data.domain[2] - data.domain[1]) .* rand(100) .+ data.domain[1]

    # A random number to use as an arbitrary additive constant.
    alpha = randn() + im * randn()

    # Check operation in the face of empty arguments.
    f = bndfun()
    g = bndfun(x -> x, data, pref)
    @test isempty(f - f) && isempty(f - g) && isempty(g - f)

    # Check subtraction with scalars.
    f_op = x -> sin(x)
    f = bndfun(f_op, data, pref)
    @test all(test_sub_function_and_scalar(f, f_op, alpha, x))

    # Check subtraction of two BNDFUN objects.
    f_op = x -> 0.0
    f = bndfun(f_op, data, pref)
    @test all(test_sub_function_and_function(f, f_op, f, f_op, x))

    f_op = x -> exp(x) - 1
    f = bndfun(f_op, data, pref)

    g_op = x -> 1 / (1 + x^2)
    g = bndfun(g_op, data, pref)
    @test all(test_sub_function_and_function(f, f_op, g, g_op, x))

    g_op = x -> cos(1e4 * x)
    g = bndfun(g_op, data, pref)
    @test all(test_sub_function_and_function(f, f_op, g, g_op, x))

    g_op = t -> sinh(t * exp(2 * pi * im / 6))
    g = bndfun(g_op, data, pref)
    @test all(test_sub_function_and_function(f, f_op, g, g_op, x))

    # Check operation for array-valued BNDFUN objects.
    f_op = x -> [0.0, 0.0, 0.0]
    f = bndfun(f_op, data, pref)
    @test all(test_sub_function_and_function(f, f_op, f, f_op, x))

    f_op = x -> [sin(x), cos(x), exp(x)]
    f = bndfun(f_op, data, pref)
    @test all(test_sub_function_and_scalar(f, f_op, alpha, x))

    g_op = x -> [cosh(x), airyai(im * x), sinh(x)]
    g = bndfun(g_op, data, pref)
    @test all(test_sub_function_and_function(f, f_op, g, g_op, x))

    # (MATLAB >= 9.1: implicit expansion, so no dimension mismatch error.)
    g_op = x -> sin(x)
    g = bndfun(g_op, data, pref)
    ok = try
        h = f - g
        true
    catch ME
        false
    end
    @test ok

    # Check that direct construction and MINUS give comparable results.
    f = bndfun(x -> x, data, pref)
    g = bndfun(x -> cos(x) - 1, data, pref)
    h1 = f - g
    h1_vals = feval(h1, x)
    h2 = bndfun(x -> x - (cos(x) - 1), data, pref)
    h2_vals = feval(h2, x)
    @test norm(h1_vals - h2_vals, Inf) < 1e1 * eps() * vsm(h1)

    # Check that subtracting a BNDFUN and an unhappy BNDFUN gives an
    # unhappy result.
    f = bndfun(x -> cos(x + 1), data)    # Happy
    g = bndfun(x -> msqrt(x + 1), data)  # Unhappy
    h = f - g   # Subtract unhappy from happy.
    @test (!get(g, :ishappy)) && (!get(h, :ishappy))
    h = g - f   # Subtract happy from unhappy.
    @test (!get(g, :ishappy)) && (!get(h, :ishappy))

    ## Tests for UNBNDFUN:

    # Functions on [-inf b]:

    # Set the domain:
    data.domain = [-Inf, 3 * pi]
    domCheck = [-1e6, 3 * pi]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    opf = x -> x * exp(x)
    opg = x -> (1 - exp(x)) / x
    oph = x -> x * exp(x) - (1 - exp(x)) / x
    f = unbndfun(opf, data)
    g = unbndfun(opg, data)
    h = f - g

    hVals = feval(h, x)
    hExact = oph.(x)
    err = hVals - hExact
    @test norm(err, Inf) < 1e1 * eps() * vsm(h)
end
