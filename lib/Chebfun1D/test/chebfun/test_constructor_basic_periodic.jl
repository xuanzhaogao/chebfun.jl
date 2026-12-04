# Port of tests/chebfun/test_constructor_basic_periodic.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra
using ChebfunCore: vscale, evalop, linspace
using Chebfun1D: hscale

@testset "chebfun/constructor_basic_periodic" begin
    pref = chebfunpref()

    # Some basic test functions:
    FF = (x -> exp(sin(pi * x)), x -> exp.([sin(pi * x), cos(pi * x)]),
          x -> exp.([sin(pi * x), cos(pi * x), -cos(pi * x)^2]))

    _m(x) = x isa AbstractVector ? reshape(x, :, 1) : x
    errf(f, F, xx) = maximum(abs.(_m(feval(f, xx)) .- evalop(F, xx)))

    for F in FF
        # Test on [-1 1]:
        f = chebfun(F, [-1, 1], pref, "periodic")
        g = chebfun(F, [-1, 1], pref, "trig")
        xx = linspace(-1, 1, 100)
        err = errf(f, F, xx)
        @test (err < 10 * eps() * maximum(vscale(f))) && (norm(f - g) < pref.chebfuneps)
        @test err < 50 * pref.chebfuneps

        # Test on [-1 1] (no domain passed):
        f = chebfun(F, pref, "periodic")
        err = errf(f, F, xx)
        @test err < 10 * eps() * maximum(vscale(f))
        @test err < 500 * pref.chebfuneps

        # Test on [-100 100]:
        f = chebfun(F, [-100, 100], pref, "periodic")
        g = chebfun(F, [-100, 100], pref, "trig")
        xx2 = linspace(-100, 100, 100)
        err = errf(f, F, xx2)
        @test err < 1e3 * eps() * maximum(vscale(f))
        @test (err < 100 * hscale(f) * pref.chebfuneps) && (norm(f - g) < 100 * pref.chebfuneps)
    end
end
