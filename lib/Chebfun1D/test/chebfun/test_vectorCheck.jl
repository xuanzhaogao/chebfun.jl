# Port of tests/chebfun/test_vectorCheck.m
#
# MATLAB function handles are evaluated on vectors, and vectorCheck tries to
# repair handles that are not vectorised.  Plain Julia functions are evaluated
# pointwise (so they need no check); the vectorised `VecOp`s are checked by
# vectorCheck.  Each MATLAB case is ported both ways where meaningful.
using ChebfunCore, Chebfun1D, Test, LinearAlgebra
using ChebfunCore: warning_off, warning_on, linspace, normest

@testset "chebfun/vectorCheck" begin
    pref = chebfunpref()
    warning_off("CHEBFUN:CHEBFUN:vectorCheck:transpose")

    try
        # @(x) 1:
        f = chebfun(x -> 1, pref)
        g = chebfun(x -> 1 + 0 * x, pref)
        @test norm(f - g) == 0
        f = chebfun(VecOp(x -> 1), pref)
        @test norm(f - g) == 0

        # @(x) sin(x).' (a row for a column input):
        f = chebfun(VecOp(x -> permutedims(sin.(x))), pref)
        g = chebfun(sin, pref)
        @test norm(f - g) == 0
        f = chebfun(VecOp(x -> permutedims(sin.(x))))
        @test norm(f - chebfun(sin)) == 0

        # A non-vectorised function (quadgk(@cos, x, 2) in MATLAB): the
        # integral of cos from x to 2, computed by a function that only
        # accepts a scalar (a 1x1 array in MATLAB).
        sinv(x) = length(x) == 1 ? sin(2) - sin(x[1]) : error("scalar input expected")
        f = chebfun(VecOp(sinv))
        g = chebfun(VecOp(sinv), "vectorize")
        @test norm(f - g) == 0
        @test norm(f - chebfun(sinv)) == 0

        # @(x) [1 2 3]:
        f = chebfun(x -> [1 2 3], pref)
        g = chebfun([1 2 3], pref)
        @test norm(f - g) == 0
        f = chebfun(VecOp(x -> [1 2 3]), pref)
        @test norm(f - g) == 0

        # @(x) [x x].' :
        f = chebfun(VecOp(x -> permutedims([x x])), [-1, 1], pref)
        g = chebfun(x -> [x x], [-1, 1], pref)
        @test norm(f - g) == 0

        f = chebfun(VecOp(x -> permutedims([x x])), [-1, 0, 1], pref)
        g = chebfun(x -> [x x], [-1, 0, 1], pref)
        @test norm(f - g) == 0

        f = chebfun(VecOp(x -> permutedims([x x x])), [-1, 1], pref)
        g = chebfun(x -> [x x x], [-1, 1], pref)
        @test norm(f - g) == 0

        f = chebfun(VecOp(x -> permutedims([exp.(-x .^ 2) exp.(-x .^ 2)])), [0, Inf], pref)
        g = chebfun(x -> [exp(-x^2) exp(-x^2)], [0, Inf], pref)
        @test normest(f - g) < 1e-10

        # Tests from #937
        f = chebfun(VecOp(x -> [sin.(x) ones(length(x))]), pref)
        g = chebfun(x -> [sin(x) 1 + 0 * x], pref)
        @test norm(f - g) == 0

        f = chebfun(x -> [1 1], pref)
        g = chebfun([1 1], pref)
        @test norm(f - g) == 0
        f = chebfun(VecOp(x -> [1 1]), pref)
        @test norm(f - g) == 0

        # See #1671 (x/cos(x) is a matrix division for vectors in MATLAB).
        f = chebfun(x -> x / cos(x), pref)
        g = chebfun(VecOp(x -> x ./ cos.(x)), pref)
        @test norm(f - g) == 0
    finally
        warning_on("CHEBFUN:CHEBFUN:vectorCheck:transpose")
    end
end
