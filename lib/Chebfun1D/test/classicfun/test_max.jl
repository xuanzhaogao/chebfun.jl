# Port of tests/classicfun/test_max.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, SpecialFunctions
using ChebfunCore: MStruct, feval
using Base: get
using Chebfun1D: unbndfun

@testset "classicfun/max" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))

    # Spot-check the results for a given BNDFUN.
    test_spotcheck_max = function (fun_op, data, exact_max, pref)
        local f, y, x, fx, tol
        f = bndfun(fun_op, data, pref)
        y, x = findmax(f)
        fx = fun_op(x[1])
        tol = 100 * vsm(f) * eps()
        return all(abs.(y .- exact_max) .< tol) && all(abs.(fx .- exact_max) .< tol)
    end

    # Set a domain for BNDFUN.
    data = MStruct(domain = [-2.0, 7.0])

    # Spot-check the extrema for a few BNDFUN.
    @test test_spotcheck_max(x -> sin(10 * x), data, 1, pref)
    @test test_spotcheck_max(airyai, data, 0.535656656015700, pref)
    @test test_spotcheck_max(x -> -1 / (1 + x^2), data, -0.02, pref)
    @test test_spotcheck_max(x -> (x / 10)^3 * cosh(x / 10), data, 0.7^3 * cosh(0.7), pref)

    # Check operation for array-valued BNDFUN inputs.
    fun_op = x -> [sin(10 * x), airyai(x), (x / 10)^3 * cosh(x / 10)]
    f = bndfun(fun_op, data, pref)
    y, x = findmax(f)
    exact_max = [1 0.535656656015700 0.7^3 * cosh(0.7)]
    fx = [sin(10 * x[1]) airyai(x[2]) (x[3] / 10)^3 * cosh(x[3] / 10)]
    tol = 10 * vsm(f) * eps()
    @test all(abs.(y - exact_max) .< 10 * tol) && all(abs.(fx - exact_max) .< tol)

    # Test for complex-valued BNDFUN.
    @test test_spotcheck_max(x -> (x / 2) * (exp(im * (x / 2)) + im * sin(x / 2)),
                             data, -3.277598405517787 - 2.455482593827339im, pref)

    fun_op = x -> [((x - 2)^2 / 4 + 1) * exp(im * (x / 2)), -((x + 1)^2 / 4 + 1) * exp(im * (x / 2))]
    f = bndfun(fun_op, data, pref)
    y, x = findmax(f)
    exact_max = [-6.789310982858273-2.543178400749744im 15.919763683943538+5.963314870723537im]
    fx = [((x[1] - 2)^2 / 4 + 1) * exp(im * (x[1] / 2)) -((x[2] + 1)^2 / 4 + 1) * exp(im * (x[2] / 2))]
    tol = vsm(f) * eps()
    @test all(abs.(y - exact_max) .< 10 * tol) && all(abs.(fx - exact_max) .< tol)

    ## Test for UNBNDFUN:

    # Functions on [a inf]:

    # Set the domain:
    data.domain = [1.0, Inf]

    op = x -> x * exp(-x)
    f = unbndfun(op, data)
    y, x = findmax(f)
    yExact = exp(-1)
    xExact = 1
    errY = y[1] - yExact
    errX = x[1] - xExact
    @test norm([errY, errX], Inf) < 1e3 * eps() * vsm(f)
end
