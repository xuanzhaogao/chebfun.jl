# Port of tests/chebfun/test_cf.m
# (Based on the Chebfun v4 test written by LNT & Joris Van Deun, Dec. 4, 2009.)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra
using ChebfunCore: linspace

@testset "chebfun/cf" begin
    pref = chebfunpref()

    f = chebfun(exp, pref)
    p, q, r, lam = cf(f, 2; nargout = 4)
    @test abs(lam - 0.045017) < 1e-4

    f = chebfun(x -> exp(-1 + x / 2), [0, 4], pref)
    p, q, r, lam = cf(f, 2; nargout = 4)
    @test abs(lam - 0.045017) < 1e-4

    x = chebfun(x -> x, [-1, 1], pref)

    f = cos(x)
    p, q = cf(f, 1, 1; nargout = 2)
    @test abs(p(0.3) - 0.77015046914) < 1e-4

    f = abs(x)
    p, q = cf(f, 4, 4, 100; nargout = 2)
    @test norm(f - p ./ q) < 0.05

    f = exp(exp(x))
    p, q, r = cf(f, 0, 10; nargout = 3)
    xx = linspace(-1, 1, 17)
    @test norm(f(xx) - r(xx)) < 1e-4

    # Test an example that is not based on the domain [-1, 1].
    f = chebfun(exp, [2, 6], pref)
    p, q, r = cf(f, 5, 5; nargout = 3)
    xx = linspace(2, 6, 100)
    @test norm(feval(f, xx) - r(xx), Inf) < 1e-6

    # Test CF with quasimatrix and array-valued input to ensure the output is of
    # the correct form.
    f = chebfun(x -> [sin(x), cos(x), exp(x)], [-1, 1], pref)
    p, q, r, s = cf(f, 2, 2; nargout = 4)
    @test (length(p.columns) == 3) && (length(q.columns) == 3) && (length(r) == 3) && (length(s) == 3)

    f = transpose(cheb2quasi(f))
    p, q, r, s = cf(f, 2, 2; nargout = 4)
    @test (length(p.columns) == 3) && (length(q.columns) == 3) && (length(r) == 3) &&
          (length(s) == 3) && p.columns[1].isTransposed && q.columns[1].isTransposed &&
          (r isa AbstractVector) && (s isa AbstractVector)
end
