# Port of tests/classicfun/test_times.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct, feval, normest, mpower, mmax
using Base: get
using Chebfun1D: unbndfun

@testset "classicfun/times" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))
    opv = (op, x) -> (M = ChebfunCore.evalop(op, collect(Float64, vec(x))); size(M, 2) == 1 ? vec(M) : M)

    singPref = copy(pref)
    singPref.blowup = true

    # Test the multiplication of a BNDFUN F, specified by F_OP, by a scalar
    # ALPHA using a grid of points X in [a  b] for testing samples.
    test_mult_function_by_scalar = function (f, f_op, alpha, x)
        local g1, g2, r1, r2, tol
        g1 = f .* alpha
        g2 = alpha .* f
        r1 = isequal(g1, g2)
        tol = 10 * vsm(g1) * eps()
        r2 = ChebfunCore.mnorm(feval(g1, x) - opv(f_op, x) .* alpha, Inf) < tol
        return [r1, r2]
    end

    # Test the multiplication of two BNDFUN objects F and G, specified by
    # F_OP and G_OP, using a grid of points X in [a  b] for testing samples.
    # If CHECKPOS is TRUE, an additional check is performed to ensure that
    # the values of the result are all nonnegative; otherwise, this check is
    # skipped.
    test_mult_function_by_function = function (f, f_op, g, g_op, x, checkpos)
        local h, tol, res, hv
        h = f .* g
        tol = 10 * vsm(h) * eps()
        res = [all(maximum(abs.(feval(h, x) - opv(f_op, x) .* opv(g_op, x)); dims = 1) .< 1e4 * tol)]
        if checkpos
            hv = feval(h, x)
            push!(res, all(real(hv) .>= 0))   # (MATLAB >= compares real parts)
        end
        return res
    end

    # Set a domain for BNDFUN.
    data = MStruct(domain = [-2.0, 7.0])

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = (data.domain[2] - data.domain[1]) .* rand(1000) .+ data.domain[1]

    # Random numbers to use as arbitrary multiplicative constants.
    alpha = -0.194758928283640 + 0.075474485412665im
    beta = -0.526634844879922 - 0.685484380523668im

    # Check operation in the face of empty arguments.
    f = bndfun()
    g = bndfun(x -> x, data, pref)
    @test isempty(f .* f) && isempty(f .* g) && isempty(g .* f)

    # Check multiplication by scalars.
    f_op = x -> sin(x)
    f = bndfun(f_op, data, pref)
    @test all(test_mult_function_by_scalar(f, f_op, alpha, x))

    f_op = x -> [sin(x), cos(x)]
    f = bndfun(f_op, data, pref)
    @test all(test_mult_function_by_scalar(f, f_op, alpha, x))

    # Check multiplication by constant functions.
    f_op = x -> sin(x)
    f = bndfun(f_op, data, pref)
    g_op = x -> alpha
    g = bndfun(g_op, data, pref)
    @test all(test_mult_function_by_function(f, f_op, g, g_op, x, false))

    # This should fail with a dimension mismatch error from bndfun.mtimes().
    f_op = x -> [sin(x), cos(x)]
    f = bndfun(f_op, data, pref)
    g_op = x -> [alpha, beta]
    g = bndfun(g_op, data, pref)
    @test all(test_mult_function_by_function(f, f_op, g, g_op, x, false))

    # Spot-check multiplication of two bndfun objects for a few test
    # functions.
    f_op = x -> 1.0
    f = bndfun(f_op, data, pref)
    @test all(test_mult_function_by_function(f, f_op, f, f_op, x, false))

    f_op = x -> exp(x) - 1
    f = bndfun(f_op, data, pref)

    g_op = x -> 1 / (1 + x^2)
    g = bndfun(g_op, data, pref)
    @test all(test_mult_function_by_function(f, f_op, g, g_op, x, false))

    g_op = x -> cos(1e4 * x)
    g = bndfun(g_op, data, pref)
    @test all(test_mult_function_by_function(f, f_op, g, g_op, x, false))

    g_op = t -> sinh(t * exp(2 * pi * im / 6))
    g = bndfun(g_op, data, pref)
    @test all(test_mult_function_by_function(f, f_op, g, g_op, x, false))

    # Check operation for array-valued BNDFUN objects.
    f = bndfun(x -> [sin(x), cos(x), exp(x)], data, pref)
    g = bndfun(x -> tanh(x), data, pref)
    h1 = f .* g
    h2 = g .* f
    @test normest(h1 - h2) < 1000 * vsm(h1) * eps()
    h_exact = x -> [tanh.(x) .* sin.(x) tanh.(x) .* cos.(x) tanh.(x) .* exp.(x)]
    err = feval(h1, x) - h_exact(x)
    @test maximum(abs.(vec(err))) < 10 * vsm(h1) * eps()

    g = bndfun(x -> [sinh(x), cosh(x), tanh(x)], data, pref)
    h = f .* g
    h_exact = x -> [sinh.(x) .* sin.(x) cosh.(x) .* cos.(x) tanh.(x) .* exp.(x)]
    err = feval(h, x) - h_exact(x)
    @test maximum(abs.(vec(err))) < 10 * vsm(h) * eps()

    # This should fail with a dimension mismatch error.
    id = try
        g = bndfun(x -> [sinh(x), cosh(x)], data, pref)
        f .* g
        ""
    catch ME
        ME isa ChebfunError ? ME.identifier : ""
    end
    @test id == "CHEBFUN:CHEBTECH:times:dim2"

    # Check specially handled cases, including some in which an adjustment
    # for positivity is performed.
    f_op = t -> sinh(t * exp(2 * pi * im / 6))
    f = bndfun(f_op, data, pref)
    @test all(test_mult_function_by_function(f, f_op, f, f_op, x, false))

    g_op = t -> conj(sinh(t * exp(2 * pi * im / 6)))
    g = conj(f)
    @test all(test_mult_function_by_function(f, f_op, g, g_op, x, true))

    f_op = x -> exp(im * x) - 1
    f = bndfun(f_op, data, pref)
    @test all(test_mult_function_by_function(f, f_op, f, f_op, x, false))

    # Check that multiplication and direct construction give similar results.
    g_op = x -> 1 / (1 + x^2)
    g = bndfun(g_op, data, pref)
    h1 = f .* g
    h1_vals = feval(h1, x)
    h2 = bndfun(x -> f_op(x) * g_op(x), data, pref)
    h2_vals = feval(h2, x)
    @test norm(h1_vals - h2_vals, Inf) < 2e1 * eps() * vsm(h1)

    # Check that multiplying a BNDFUN by an unhappy BNDFUN gives an unhappy
    # result.
    f = bndfun(x -> cos(x + 1), data)          # Happy
    g = bndfun(x -> ChebfunCore.msqrt(x + 1), data) # Unhappy
    h = f .* g   # Multiply unhappy by happy.
    @test (!get(g, :ishappy)) && (!get(h, :ishappy))
    h = g .* f   # Multiply happy by unhappy.
    @test (!get(g, :ishappy)) && (!get(h, :ishappy))

    # Test on singular BNDFUN.

    # Case of a scalar and a function:
    c = 3
    pow = -0.5
    op = x -> mpower(x - data.domain[2], pow) * sin(x)
    op_exact = x -> c * mpower(x - data.domain[2], pow) * sin(x)
    singData = copy(data)
    singData.exponents = [0, pow]
    f = bndfun(op, singData, singPref)
    g = c .* f
    g_exact = bndfun(op_exact, singData, singPref)

    err = norm(feval(g, x) - feval(g_exact, x), Inf)
    tol = 1e2 * eps() * norm(feval(g_exact, x), Inf)
    @test err < tol

    # Case of two functions:
    pow1 = -0.3
    pow2 = -0.5
    op1 = x -> mpower(x - data.domain[2], pow1) * sin(x)
    op2 = x -> mpower(x - data.domain[2], pow2) * cos(3 * x)
    op_exact = x -> mpower(x - data.domain[2], pow1 + pow2) * sin(x) * cos(3 * x)
    singData = copy(data)
    singData.exponents = [0, pow1]
    f = bndfun(op1, singData, singPref)
    singData.exponents = [0, pow2]
    g = bndfun(op2, singData, singPref)
    h = f .* g
    singData.exponents = [0, pow1 + pow2]
    h_exact = bndfun(op_exact, singData, singPref)

    err = norm(feval(h, x) - feval(h_exact, x), Inf)
    tol = 1e2 * eps() * norm(feval(h_exact, x), Inf)
    @test err < tol

    ## Tests for UNBNDFUN:

    # Functions on [-inf inf]:

    # Set the domain:
    data.domain = [-Inf, Inf]
    domCheck = [-1e2, 1e2]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    opf = x -> x^2 * exp(-x^2)
    opg = x -> (1 - exp(-x^2)) / x
    oph = x -> x * exp(-x^2) * (1 - exp(-x^2))
    f = unbndfun(opf, data)
    g = unbndfun(opg, data)
    h = f .* g
    hVals = feval(h, x)
    hExact = oph.(x)
    err = norm(hVals - hExact, Inf)
    tol = eps() * vsm(f)
    @test err < 2 * tol
end
