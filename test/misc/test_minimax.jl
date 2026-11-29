# Port of tests/misc/test_minimax.m
using Chebfun, Test, LinearAlgebra, Random
using Chebfun: linspace, warning_off, warning_on, msort

function _hasm_mm(f, types...)
    f isa Symbol && (isdefined(Chebfun, f) || return false; f = getfield(Chebfun, f))
    hasmethod(f, Tuple{types...}) || return false
    return occursin("ChebFun", string(which(f, Tuple{types...}).sig))
end

@testset "misc/minimax" begin
    # needs calculus: chebcoeffs, norm, roots; core: simplify, splitting;
    # arith: abs, power, rdivide, minus with breakpoints.
    HAS_BASE = _hasm_mm(:chebcoeffs, ChebFun, Int) && _hasm_mm(LinearAlgebra.norm, ChebFun, Float64) &&
               _hasm_mm(:roots, ChebFun, String) && _hasm_mm(:simplify, ChebFun) &&
               isdefined(Chebfun, :chebfun_constructorSplit) &&
               _hasm_mm(:minandmax, ChebFun)   # (norm(f, Inf) uses arith's minandmax)
    HAS_ARITH = _hasm_mm(abs, ChebFun) && _hasm_mm(:rdivide, ChebFun, ChebFun) &&
                _hasm_mm(:power, ChebFun, Int)
    if !HAS_BASE
        @test_broken false   # needs calculus: chebcoeffs, norm, roots; core: simplify, splitting
    else
        # Generate a few random points to use as test values.
        Random.seed!(6178)
        xx = 2 * rand(100) .- 1

        x = chebfun(x -> x, [-1, 1])

        if HAS_ARITH
            # Test known exact answer.
            f = abs(x) + x
            pexact = 0.5 + x
            pbest = minimax(f, 1)
            err = norm(pbest - pexact)
            @test err < 1e-10
        else
            @test_broken false   # needs arith: abs
        end

        # Test minimax() and cf().
        f = exp(sin(exp(x)))
        pcf = cf(f, 7)
        pbest = minimax(f, 7)
        @test norm(pcf - pbest) < 0.0003

        if HAS_ARITH
            # Test rational mode.
            f = ((x + 3) .* (x - 0.5)) ./ (x .^ 2.0 - 4)
            _, _, rbest = minimax(f, 2, 2, "tol", 1e-12, "maxIter", 20; nargout = 3)
            @test norm(f(xx) - rbest(xx), Inf) < 1e-10

            # Test an example with a breakpoint.
            x = chebfun(x -> x, [-1, 0, 1])
            f = ((x - 3) .* (x + 0.2) .* (x - 0.7)) ./ ((x - 1.5) .* (x + 2.1))
            _, _, rbest = minimax(f, 3, 2; nargout = 3)
            @test norm(f(xx) - rbest(xx), Inf) < 1e-10

            # Test an example from ATAP.
            x = chebfun(x -> x)
            f = abs(x)
            pbest = minimax(f, 3)
            pbest_exact = x .^ 2.0 + 1 / 8
            @test norm(pbest(xx) - pbest_exact(xx), Inf) < 10 * eps()
        else
            @test_broken false   # needs arith: power, rdivide, abs
        end

        # Test a zero function (#1656)
        x = chebfun(x -> x)
        f = 0 * x
        pbest = minimax(f, 2)
        pbest_exact = 0 * x
        @test norm(pbest(xx) - pbest_exact(xx), Inf) < 10 * eps()

        if HAS_ARITH
            # Tests giving trouble on 26 Aug 2016:
            f = abs(x)
            p, q = minimax(f, 0, 0; nargout = 2)
            err = norm(f - p ./ q, Inf)
            @test abs(err - 0.5) < 1e-10

            p, q = minimax(f, 2, 2; nargout = 2)
            err = norm(f - p ./ q, Inf)
            @test abs(err - 0.043689) < 1e-3

            # Make sure that it works for m=0 and odd f.
            f = x .^ 3.0
            ok = try
                _, _ = minimax(f, 0, 2; nargout = 2)
                true
            catch
                false
            end
            @test ok
        else
            @test_broken false   # needs arith: abs, power, rdivide
        end

        # A function with huge amplitude
        f1 = chebfun(x -> exp(x))
        p1 = minimax(f1, 7)
        err1 = norm(f1 - p1, Inf)
        f2 = chebfun(x -> 1e100 * exp(x))
        p2 = minimax(f2, 7)
        err2 = norm(f2 - p2, Inf)
        @test abs(err1 - err2 / 1e100) < 1e-3

        # A function with tiny amplitude
        f1 = chebfun(x -> exp(x))
        _, _, r1 = minimax(f1, 1, 3; nargout = 3)
        sample1 = r1(0.3) - f1(0.3)
        f2 = chebfun(x -> 1e-100 * exp(x))
        _, _, r2 = minimax(f2, 1, 3; nargout = 3)
        sample2 = r2(0.3) - f2(0.3)
        @test abs(sample1 - sample2 * 1e100) < 1e-3

        if HAS_ARITH
            # A function on a big domain
            x = chebfun(x -> x, 1e30 * [-1, 2])
            f = abs(x)
            p = minimax(f, 30)
            @test (norm(f - p, Inf) / 1e30 - 0.0135210) < 0.01

            # Higher degree abs(x) approximation
            x = chebfun(x -> x)
            f = abs(x)
            _, _, _, err, _ = minimax(f, 30, 30, "silent"; nargout = 5)
            @test abs(err - 2.1739878e-7) / 2.1739878e-7 < 1e-3
        else
            @test_broken false   # needs arith: abs
        end

        # Check correct output formatting for polynomial Remez
        f = chebfun(x -> exp(x))
        p, err = minimax(f, 7; nargout = 2)
        @test abs(norm(f - p, Inf) - err) < 1e-14

        # Test the usage of function handle and string inputs (strings are not
        # supported in Julia; compare a function and a chebfun input).
        p2, err2 = minimax(x -> exp(x), 5; nargout = 2)
        p3, err3 = minimax(chebfun(x -> exp(x)), 5; nargout = 2)
        @test abs(err2 - err3) < 1e-15

        if HAS_ARITH && _hasm_mm(sqrt, ChebFun)
            # Test the use of minimax on a singfun object (#1405)
            x = chebfun(x -> x)
            f = sqrt(abs(x - 0.1))
            p, err = minimax(f, 5; nargout = 2)
            xx2 = linspace(-1, 1, 10000)
            norme1 = maximum(abs.(f(xx2) - p(xx2)))
            @test abs(err - norme1) / err < 1e-4

            _, _, r, err, _ = minimax(f, 4, 4, "silent"; nargout = 5)
            norme2 = maximum(abs.(f(xx2) - r(xx2)))
            @test abs(err - norme2) / err < 1e-4

            x = chebfun(x -> x)
            f = 1e40 * abs(x)
            p, q, rh, err = minimax(f, 5, 5; nargout = 4)
            @test err < 1e38
        else
            @test_broken false   # needs arith: abs, sqrt (singfun)
        end

        # Test poles and zeros of the best approximation
        p, q, _, _, status = minimax(x -> sqrt(x), [0, 1], 4, 4; nargout = 5)
        zer1 = roots(p, "all")
        zer1 = msort(zer1)
        zer2 = msort(status.zer)
        pol1 = roots(q, "all")
        pol1 = msort(pol1)
        pol2 = msort(status.pol)
        @test norm(zer1 - zer2, Inf) / norm(zer1, Inf) < 1e-5 &&
              norm(pol1 - pol2, Inf) / norm(pol1, Inf) < 1e-5

        # Test for issue #2244
        p1, err1 = minimax(exp, 5; nargout = 2)
        p2, err2 = minimax(x -> exp(x), 5; nargout = 2)
        @test err1 == err2
    end
end
