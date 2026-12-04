# Port of tests/classicfun/test_minandmax.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, SpecialFunctions
using ChebfunCore: MStruct, feval, minandmax, mmax, mnorm, mpower
using Base: get
using Chebfun1D: unbndfun

@testset "classicfun/minandmax" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))
    opv = (op, x) -> (M = ChebfunCore.evalop(op, collect(Float64, vec(x))); size(M, 2) == 1 ? vec(M) : M)

    singPref = copy(pref)
    singPref.blowup = true

    # Spot-check the results for a given BNDFUN.  (MATLAB max ignores NaNs.)
    test_spotcheck_minmax = function (fun_op, data, exact_min, exact_max, pref)
        local f, y, x, y_exact, fx
        f = bndfun(fun_op, data, pref)
        y, x = minandmax(f)
        y_exact = [exact_min; exact_max]
        fx = opv(fun_op, x)
        return (mmax(vec(abs.(vec(y) - y_exact))) < 100 * eps()) &&
               (mmax(vec(abs.(fx - y_exact))) < 10 * eps())
    end

    # Set a domain for BNDFUN.
    data = MStruct(domain = [-2.0, 7.0])

    # Spot-check the extrema for a few BNDFUN.
    @test test_spotcheck_minmax(x -> sin(10 * x), data, -1, 1, pref)
    @test test_spotcheck_minmax(x -> real(airyai(x)), data, 7.492128863997157e-07, 0.535656656015700, pref)
    @test test_spotcheck_minmax(x -> -1 / (1 + x^2), data, -1, -0.02, pref)
    @test test_spotcheck_minmax(x -> (x / 10)^3 * cosh(x / 10), data,
                                (-0.2)^3 * cosh(-0.2), 0.7^3 * cosh(0.7), pref)

    # Check operation for array-valued inputs.
    fun_op = x -> [sin(10 * x), real(airyai(x)), (x / 10)^3 * cosh(x / 10)]
    f = bndfun(fun_op, data, pref)
    y, x = minandmax(f)
    y_exact = [-1 7.492128863997157e-07 (-0.2)^3 * cosh(-0.2)
               1 0.535656656015700 0.7^3 * cosh(0.7)]
    @test all(abs.(vec(y) - vec(y_exact)) .< 100 * eps())

    # Check that the points x are indeed extreme points of the function
    # operator.
    ok = true
    for k in 1:size(f, 2)
        fx = opv(fun_op, x[:, k])
        if maximum(abs.(fx[:, k] - y_exact[:, k])) > 10 * eps()
            ok = false
            break
        end
    end
    @test ok

    # Test complex-array-valued BNDFUN objects.
    f = bndfun(x -> [exp(sin(2 * x)), im * cos(20 * x)], data)
    vals, pos = minandmax(f)
    f1 = bndfun(x -> exp(sin(2 * x)), data)
    vals1, pos1 = minandmax(f1)
    f2 = bndfun(x -> im * cos(20 * x), data)
    vals2, pos2 = minandmax(f2)
    @test mnorm(abs.(vals) - abs.([vals1 vals2]), Inf) < 100 * vsm(f) * eps()

    # Test on singular BNDFUN.
    pow = -0.5
    op = x -> mpower(x - data.domain[1], pow) * (sin(x)^2)
    singData = copy(data)
    singData.exponents = [pow, 0]
    @test test_spotcheck_minmax(op, singData, 0, Inf, singPref)

    # Test complex-array-valued BNDFUN.
    f = bndfun(x -> [exp(sin(2 * x)), im * cos(20 * x)], data)
    vals, pos = minandmax(f)
    f1 = bndfun(x -> exp(sin(2 * x)), data)
    vals1, pos1 = minandmax(f1)
    f2 = bndfun(x -> im * cos(20 * x), data)
    vals2, pos2 = minandmax(f2)
    @test mnorm(abs.(vals) - abs.([vals1 vals2]), Inf) < 100 * vsm(f) * eps()

    ## Tests for UNBNDFUN:

    # Doubly-infinite domain:

    # Set the domain:
    data.domain = [-Inf, Inf]

    op = x -> (1 - exp(-x^2)) / x
    f = unbndfun(op, data)
    vals, pos = minandmax(f)
    # These exact solutions are obtained using Mathematica:
    vExact = [-0.6381726863389515; 0.6381726863389515]
    pExact = [-1.120906422778534; 1.120906422778534]
    errV = vec(vals) - vExact
    errP = vec(pos) - pExact
    @test (norm(errV, Inf) < 1e1 * eps() * vsm(f)) && (norm(errP, Inf) < 1e2 * eps() * vsm(f))
end
