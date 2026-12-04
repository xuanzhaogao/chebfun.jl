# Port of tests/classicfun/test_rdivide.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct, feval, mnorm, mpower
using Base: get
using Chebfun1D: unbndfun

@testset "classicfun/rdivide" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))
    opv = (op, x) -> (M = ChebfunCore.evalop(op, collect(Float64, vec(x))); size(M, 2) == 1 ? vec(M) : M)

    singPref = copy(pref)
    singPref.blowup = true

    # Test the division of a BNDFUN F, specified by F_OP, by a scalar ALPHA
    # using a grid of points X in [-1  1] for testing samples.
    test_div_function_by_scalar = function (f, f_op, alpha, x)
        local g, err, tol
        g = f ./ alpha
        err = mnorm(feval(g, x) - opv(f_op, x) ./ alpha, Inf)
        tol = 10 * vsm(g) * eps()
        return err < tol
    end

    # Test the division of a scalar ALPHA by a BNDFUN, specified by F_OP,
    # using a grid of points X in [-1  1] for testing samples.
    test_div_scalar_by_function = function (alpha, f, f_op, x)
        local g, err, tol
        g = alpha ./ f
        err = mnorm(feval(g, x) - alpha ./ opv(f_op, x), Inf)
        tol = 1e4 * vsm(g) * eps()
        return err < tol
    end

    # Test the division of two BNDFUN objects F and G, specified by F_OP and
    # G_OP, using a grid of points X in [-1  1] for testing samples.
    test_div_function_by_function = function (f, f_op, g, g_op, x)
        local h, err, tol
        h = f ./ g
        err = mnorm(feval(h, x) - opv(f_op, x) ./ opv(g_op, x), Inf)
        tol = 1e5 * vsm(h) * eps()
        return err < tol
    end

    # Set a domain for BNDFUN.
    data = MStruct(domain = [-2.0, 7.0])

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = (data.domain[2] - data.domain[1]) .* rand(1000) .+ data.domain[1]

    # Random numbers to use as arbitrary constants.
    alpha = -0.194758928283640 + 0.075474485412665im
    beta = -0.526634844879922 - 0.685484380523668im

    # Check division by single scalars.
    f_op = x -> sin(x)
    f = bndfun(f_op, data, pref)
    @test test_div_function_by_scalar(f, f_op, alpha, x)

    g = f ./ 0
    @test isnan(g)

    f_op = x -> [sin(x), cos(x)]
    f = bndfun(f_op, data, pref)
    @test test_div_function_by_scalar(f, f_op, alpha, x)

    g = f ./ 0
    @test isnan(g)

    # Check division by a row matrix of scalars in the case of an
    # array-valued BNDFUN object.
    g = f ./ [alpha beta]
    g_exact = x -> [sin.(x) ./ alpha cos.(x) ./ beta]
    @test mnorm(feval(g, x) - g_exact(x), Inf) < 10 * vsm(g) * eps()

    g = f ./ [alpha 0]
    isn = isnan.(feval(g, x))
    @test isnan(g) && !any(isn[:, 1]) && all(isn[:, 2])

    # Check division of a scalar by a BNDFUN object.
    f_op = x -> exp(x)
    f = bndfun(x -> exp(x), data, pref)
    @test test_div_scalar_by_function(alpha, f, f_op, x)

    # Check division of two BNDFUN objects.
    g_op = x -> exp(x)
    g = bndfun(g_op, data, pref)

    f_op = x -> exp(x) - 1
    f = bndfun(f_op, data, pref)
    @test test_div_function_by_function(f, f_op, g, g_op, x)

    f_op = x -> 1 / (1 + x^2)
    f = bndfun(f_op, data, pref)
    @test test_div_function_by_function(f, f_op, g, g_op, x)

    f_op = x -> cos(1e4 * x)
    f = bndfun(f_op, data, pref)
    @test test_div_function_by_function(f, f_op, g, g_op, x)

    f_op = t -> sinh(t * exp(2 * pi * im / 6))
    f = bndfun(f_op, data, pref)
    @test test_div_function_by_function(f, f_op, g, g_op, x)

    # Check that direct construction and RDIVIDE give comparable results.
    f = bndfun(x -> sin(x), data, pref)
    h1 = f ./ alpha
    h2 = bndfun(x -> sin(x) / alpha, data, pref)
    @test norm(feval(h1, x) - feval(h2, x), Inf) < 10 * vsm(h2) * eps()

    g = bndfun(x -> exp(x), data, pref)
    h1 = f ./ g
    h2 = bndfun(x -> sin(x) / exp(x), data, pref)
    @test norm(feval(h1, x) - feval(h2, x), Inf) < 5e3 * vsm(h2) * eps()

    # Test on singular BNDFUN.
    pow1 = -0.5
    pow2 = -0.3
    op1 = x -> mpower(x - data.domain[2], pow1) * sin(x)
    op2 = x -> mpower(x - data.domain[2], pow2) * (cos(x)^2 + 1)
    singData = copy(data)
    singData.exponents = [0, pow1]
    f = bndfun(op1, singData, singPref)
    singData.exponents = [0, pow2]
    g = bndfun(op2, singData, singPref)
    h = f ./ g
    vals_h = feval(h, x)
    pow = pow1 - pow2
    op = x -> mpower(x - data.domain[2], pow) * (sin(x) / (cos(x)^2 + 1))
    h_exact = op.(x)
    @test norm(vals_h - h_exact, Inf) < 1e2 * eps() * norm(h_exact, Inf)

    ## Tests for UNBNDFUN:

    # Functions on [2 inf]:

    # Set the domain:
    data.domain = [2.0, Inf]
    domCheck = [2.0, 1e2]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    opf = x -> exp(-x^2)
    opg = x -> x^2
    oph = x -> exp(-x^2) * x^-2
    f = unbndfun(opf, data)
    g = unbndfun(opg, data)
    h = f ./ g
    hVals = feval(h, x)
    hExact = oph.(x)
    err = hVals - hExact
    @test norm(err, Inf) < 1e1 * eps() * vsm(f)
end
