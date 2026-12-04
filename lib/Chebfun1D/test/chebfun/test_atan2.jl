# Port of tests/chebfun/test_atan2.m
# (MATLAB atan2(y, x) on numbers is Julia atan(y, x).)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using Chebfun1D: atan2
using ChebfunCore: linspace

@testset "chebfun/atan2" begin
    pref = chebfunpref()

    a = -2.25 * pi
    b = 2.25 * pi

    ## Scalar-valued, tan(f, g):
    x = chebfun(x -> x, [a, b], pref)
    f = 0.5 + sin(x) .* exp(-0.1 * x .^ 2)
    g = cos(x) .* (1 + x .^ 2)
    h = atan2(f, g)
    tol = 10 * eps()

    xx = linspace(0.99 * a, 0.99 * b, 100)
    ff = feval(f, xx)
    gg = feval(g, xx)
    hh = atan.(ff, gg)
    @test norm(feval(h, xx) - hh, Inf) < 1e2 * tol              # pass(1)

    ends = h.domain[[1, end]]
    fi = feval(f, ends)
    gi = feval(g, ends)
    hi = atan.(fi, gi)
    @test norm(hi - h.pointValues[[1, end]]) < 2 * tol          # pass(2)

    ## Scalar-valued, tan(g, f):
    h = atan2(g, f)
    tol = 1e3 * eps() * vscale(h)
    hh = atan.(gg, ff)
    err = norm(feval(h, xx) - hh, Inf)
    @test err < tol                                             # pass(3)

    ends = h.domain[[1, end]]
    hi = atan.(feval(g, ends), feval(f, ends))
    @test norm(hi - h.pointValues[[1, end]]) < tol              # pass(4)

    ## y has a zero FUN:
    x = chebfun(x -> x)     # (MATLAB: chebfun('x'))
    f = 0 * x
    g = sin(4 * x)
    h = atan2(f, g)
    tol = 10 * eps()

    xx = linspace(-0.99, 0.99, 100)
    ff = feval(f, xx)
    gg = feval(g, xx)
    hh = atan.(ff, gg)
    @test norm(feval(h, xx) - hh, Inf) <= 10 * vscale(h) * eps()   # pass(5)

    ## x has a zero FUN:
    h = atan2(g, f)
    tol = 10 * eps()

    hh = atan.(gg, ff)
    @test norm(feval(h, xx) - hh, Inf) <= 10 * vscale(h) * eps()   # pass(6)
end
