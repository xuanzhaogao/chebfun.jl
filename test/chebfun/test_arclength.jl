# Port of tests/chebfun/test_arclength.m
using Chebfun, Test, LinearAlgebra

@testset "chebfun/arclength" begin
    pref = chebfunpref()

    # A simple example:
    f = chebfun(x -> sin(50 * x))
    # needs arith: power, sqrt
    @test_broken begin
        l = arcLength(f)
        # The exact result is obtained using method 'integral' of Matlab:
        lExact = 63.549358387599270
        err = abs(l - lExact)
        tol = 1e6 * lExact * vscale(f) * eps()
        err < tol
    end

    # needs core: restrict; arith: power, sqrt
    @test_broken begin
        dom = [-0.5, 0.7]
        lPart = arcLength(restrict(f, dom))
        lPartExact = 38.339961332457015
        err = abs(lPart - lPartExact)
        tol = 1e7 * lPartExact * vscale(f) * eps()
        err < tol
    end

    # A piecewise smooth CHEBFUN:
    # needs arith: power, sqrt
    @test_broken begin
        f = chebfun(Any[x -> sin(x), x -> cos(2 * x)], [-1, 1, 2])
        l = arcLength(f)
        lExact = 4.044985856867475
        err = abs(l - lExact)
        err < 10 * lExact * vscale(f) * eps()
    end

    # A complex-valued CHEBFUN - A unit circle in the complex plane:
    # needs arith: abs
    @test_broken begin
        f = chebfun(x -> exp(2 * pi * im * x), [0, 1])
        l = arcLength(f)
        lExact = 2 * pi
        err = abs(l - lExact)
        err < 10 * lExact * vscale(f) * eps()
    end

    # Array-valued CHEBFUN:
    # needs arith: power, sqrt; struct: scalar vscale
    @test_broken begin
        f = chebfun(x -> [sin(x), cos(2 * x)])
        l = arcLength(f, [-0.6, 0.9])
        lExact = [2.019977962648605 2.482606372493216]
        err = abs.(l - lExact)
        norm(err, Inf) < 1e3 * maximum(lExact * vscale(f) * eps())
    end

    # Test on finite SINGFUN:
    # needs core: splitting; arith: power, sqrt
    @test_broken begin
        f = chebfun(x -> sin(2 * x) * ((x + 1)^0.5), "exps", [0.5, 0], "splitting", "on")
        l = arcLength(f)
        lExact = 3.452674964506957
        err = abs(l - lExact)
        err < 1e3 * lExact * vscale(f) * eps()
    end
end
