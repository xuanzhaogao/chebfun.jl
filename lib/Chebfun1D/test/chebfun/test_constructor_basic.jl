# Port of tests/chebfun/test_constructor_basic.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra
using ChebfunCore: vscale, evalop, linspace
using Chebfun1D: hscale

@testset "chebfun/constructor_basic" begin
    pref = chebfunpref()

    # Some basic test functions:
    FF = (sin, x -> [sin(x), cos(x)], x -> [sin(x), cos(x), exp(-x)])

    # Values as an n x m matrix:
    _m(x) = x isa AbstractVector ? reshape(x, :, 1) : x
    errf(f, F, xx) = maximum(abs.(_m(feval(f, xx)) .- evalop(F, xx)))

    for F in FF
        # Test on [-1 1]:
        f = chebfun(F, [-1, 1], pref)
        xx = linspace(-1, 1, 100)
        err = errf(f, F, xx)
        @test err < 10 * eps() * maximum(vscale(f))
        @test err < 50 * pref.chebfuneps

        # Test on [-1 1] (no domain passed):
        f = chebfun(F, pref)
        err = errf(f, F, xx)
        @test err < 10 * eps() * maximum(vscale(f))
        @test err < 500 * pref.chebfuneps

        # Test on [0 10000]:
        f = chebfun(F, [0, 10000], pref)
        xx2 = linspace(0, 10000, 100)
        err = errf(f, F, xx2)
        @test err < 1e4 * eps() * maximum(vscale(f))
        @test err < 1e2 * hscale(f) * pref.chebfuneps

        # Test on piecewise domain:
        f = chebfun(F, [-1, 0, 0.5, sqrt(pi / 4), 1], pref)
        err = errf(f, F, xx)
        @test err < 10 * eps() * maximum(vscale(f))
        @test err < 100 * pref.chebfuneps
    end
end
