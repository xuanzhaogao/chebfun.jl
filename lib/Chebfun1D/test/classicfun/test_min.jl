# Port of tests/classicfun/test_min.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, SpecialFunctions
using ChebfunCore: MStruct, feval
using Base: get
using Chebfun1D: unbndfun

@testset "classicfun/min" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))

    singPref = copy(pref)
    singPref.blowup = true

    # Spot-check the results for a given BNDFUN.
    test_spotcheck_min = function (fun_op, data, exact_min, pref)
        local f, y, x, fx, err1, err2, tol
        f = bndfun(fun_op, data, pref)
        y, x = findmin(f)
        fx = fun_op(x[1])
        err1 = abs(y[1] - exact_min)
        err2 = abs(fx - exact_min)
        tol = 2e3 * vsm(f) * eps()
        return (err1 < tol) && (err2 < tol)
    end

    # Set a domain for BNDFUN.
    data = MStruct(domain = [-2.0, 7.0])

    # Spot-check the extrema for a few BNDFUN.
    @test test_spotcheck_min(x -> -sin(10 * x), data, -1, pref)
    @test test_spotcheck_min(x -> -real(airyai(x)), data, -0.535656656015700, pref)
    @test test_spotcheck_min(x -> 1 / (1 + x^2), data, 0.02, pref)
    @test test_spotcheck_min(x -> -(x / 10)^3 * cosh(x / 10), data, -0.7^3 * cosh(0.7), pref)

    # Check operation for array-valued BNDFUN inputs.
    fun_op = x -> -[sin(10 * x), real(airyai(x)), (x / 10)^3 * cosh(x / 10)]
    f = bndfun(fun_op, data, pref)
    y, x = findmin(f)
    exact_max = -[1 0.535656656015700 0.7^3 * cosh(0.7)]
    fx = -[sin(10 * x[1]) airyai(x[2]) (x[3] / 10)^3 * cosh(x[3] / 10)]
    tol = 10 * vsm(f) * eps()
    @test all(abs.(y - exact_max) .< 10 * tol) && all(abs.(fx - exact_max) .< tol)

    # Test for complex-valued BNDFUN.
    @test test_spotcheck_min(x -> (x / 2) * (exp(im * (x / 2)) + im * sin(x / 2)), data, 0, pref)
    fun_op1 = x -> ((x - 2)^2 / 4 + 1) * exp(im * (x / 2))
    fun_op2 = x -> -((x + 1)^2 / 4 + 1) * exp(im * (x / 2))
    f = bndfun(x -> [fun_op1(x), fun_op2(x)], data, pref)
    y, x = findmin(f)
    exact_min = [exp(im) -exp(-im / 2)]
    fx = [fun_op1(x[1]) fun_op2(x[2])]
    tol = 10 * vsm(f) * eps()
    @test all(abs.(y - exact_min) .< 10 * tol) && all(abs.(fx - exact_min) .< 10 * tol)

    ## Test for UNBNDFUN:

    # Functions on [-inf b]:

    # Set the domain:
    data.domain = [-Inf, -3 * pi]

    # A blow-up function:
    op = x -> x * (5 + exp(x^3)) / (data.domain[2] - x)
    singData = copy(data)
    singData.exponents = [0, -1]
    f = unbndfun(op, singData, singPref)
    y, x = findmin(f)
    yExact = -Inf
    xExact = data.domain[2]
    errX = x[1] - xExact
    @test (norm(errX, Inf) < eps() * vsm(f)) && (y[1] == yExact)
end
