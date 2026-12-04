# Port of tests/classicfun/test_plus.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using ChebfunCore: MStruct, feval, msqrt, mnorm, mpower
using Base: get
using Chebfun1D: unbndfun

@testset "classicfun/plus" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))
    opv = (op, x) -> (M = ChebfunCore.evalop(op, collect(Float64, vec(x))); size(M, 2) == 1 ? vec(M) : M)

    singPref = copy(pref)
    singPref.blowup = true

    # Test the addition of a BNDFUN F, specified by F_OP, to a scalar ALPHA
    # using a grid of points X in [a  b] for testing samples.
    test_add_function_to_scalar = function (f, f_op, alpha, x)
        local g1, g2, r1, r2
        g1 = f + alpha
        g2 = alpha + f
        r1 = isequal(g1, g2)
        r2 = mnorm(feval(g1, x) - (opv(f_op, x) .+ alpha), Inf) < 10 * vsm(g1) * eps()
        return [r1, r2]
    end

    # Test the addition of two BNDFUN objects F and G, specified by F_OP and
    # G_OP, using a grid of points X in [-1  1] for testing samples.
    test_add_function_to_function = function (f, f_op, g, g_op, x)
        local h1, h2, r1, r2
        h1 = f + g
        h2 = g + f
        r1 = isequal(h1, h2)
        r2 = mnorm(feval(h1, x) - (opv(f_op, x) + opv(g_op, x)), Inf) <= 100 * vsm(h1) * eps()
        return [r1, r2]
    end

    # Set a domain for BNDFUN.
    data = MStruct(domain = [-2.0, 7.0])

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = (data.domain[2] - data.domain[1]) .* rand(100) .+ data.domain[1]

    # A random number to use as an arbitrary additive constant.
    alpha = -0.194758928283640 + 0.075474485412665im

    # Check operation in the face of empty arguments.
    f = bndfun()
    g = bndfun(x -> x, data, pref)
    @test isempty(f + f) && isempty(f + g) && isempty(g + f)

    # Check addition with scalars.
    f_op = x -> sin(x)
    f = bndfun(f_op, data, pref)
    @test all(test_add_function_to_scalar(f, f_op, alpha, x))

    # Check addition of two BNDFUN objects.
    f_op = x -> 0.0
    f = bndfun(f_op, data, pref)
    @test all(test_add_function_to_function(f, f_op, f, f_op, x))

    f_op = x -> exp(x) - 1
    f = bndfun(f_op, data, pref)

    g_op = x -> 1 / (1 + x^2)
    g = bndfun(g_op, data, pref)
    @test all(test_add_function_to_function(f, f_op, g, g_op, x))

    g_op = x -> cos(1e4 * x)
    g = bndfun(g_op, data, pref)
    @test all(test_add_function_to_function(f, f_op, g, g_op, x))

    g_op = t -> sinh(t * exp(2 * pi * im / 6))
    g = bndfun(g_op, data, pref)
    @test all(test_add_function_to_function(f, f_op, g, g_op, x))

    # Check operation for array-valued BNDFUN objects.
    f_op = x -> [0.0, 0.0, 0.0]
    f = bndfun(f_op, data, pref)
    @test all(test_add_function_to_function(f, f_op, f, f_op, x))

    f_op = x -> [sin(x), cos(x), exp(x)]
    f = bndfun(f_op, data, pref)
    @test all(test_add_function_to_scalar(f, f_op, alpha, x))

    g_op = x -> [cosh(x), airyai(im * x), sinh(x)]
    g = bndfun(g_op, data, pref)
    @test all(test_add_function_to_function(f, f_op, g, g_op, x))

    # (MATLAB >= 9.1: implicit expansion, so no dimension mismatch error.)
    g_op = x -> sin(x)
    g = bndfun(g_op, data, pref)
    ok = try
        h = f + g
        true
    catch ME
        false
    end
    @test ok

    # Check that direct construction and PLUS give comparable results.
    tol = 10 * eps()
    f = bndfun(x -> x, data, pref)
    g = bndfun(x -> cos(x) - 1, data, pref)
    h1 = f + g
    h2 = bndfun(x -> x + cos(x) - 1, data, pref)
    @test norm(feval(h1, x) - feval(h2, x), Inf) < 2 * tol

    # Check that adding a BNDFUN to an unhappy BNDFUN gives an unhappy
    # result.
    f = bndfun(x -> cos(x + 1), data)    # Happy
    g = bndfun(x -> msqrt(x + 1), data)  # Unhappy
    h = f + g   # Add unhappy to happy.
    @test (!get(g, :ishappy)) && (!get(h, :ishappy))
    h = g + f   # Add happy to unhappy.
    @test (!get(g, :ishappy)) && (!get(h, :ishappy))

    # Test on singular BNDFUN.
    pow = -1
    op1 = x -> mpower(x - data.domain[2], pow) * sin(x)
    op2 = x -> mpower(x - data.domain[2], pow) * cos(3 * x)
    singData = copy(data)
    singData.exponents = [0, pow]
    f = bndfun(op1, singData, singPref)
    g = bndfun(op2, singData, singPref)
    h = f + g
    vals_h = feval(h, x)
    op = x -> mpower(x - data.domain[2], pow) * (sin(x) + cos(3 * x))
    h_exact = op.(x)
    @test norm(vals_h - h_exact, Inf) < 1e3 * max(eps(), eps()) * norm(h_exact, Inf)

    ## Test for UNBNDFUN:

    # Functions on [-inf inf]:

    # Set the domain:
    data.domain = [-Inf, Inf]
    domCheck = [-1e2, 1e2]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    opf = x -> exp(-x^2)
    opg = x -> x^2 * exp(-x^2)
    oph = x -> exp(-x^2) + x^2 * exp(-x^2)
    f = unbndfun(opf, data)
    g = unbndfun(opg, data)
    h = f + g
    hVals = feval(h, x)
    hExact = oph.(x)
    err = hVals - hExact
    @test norm(err, Inf) < 1e1 * eps() * vsm(h)
end
