# Port of tests/misc/test_chebvar.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra

@testset "misc/chebvar" begin
    pref = chebfunpref()

    # (MATLAB command syntax `chebvar x` -> the macro `@chebvar x`.)
    @chebvar x
    f = sin(x)
    g = chebfun(sin, pref)
    @test norm(f - g, Inf) < eps()

    @chebvar x [0 10]
    f = sin(x .^ 2) + sin(x) .^ 2
    g = chebfun(x -> sin(x^2) + sin(x)^2, [0, 10], pref)
    @test norm(f - g, Inf) < 1e4 * eps()

    @chebvar x y z [0 1]
    f = sin(x)
    g = cos(y)
    h = chebfun(x -> sin(x) + cos(x), [0, 1], pref)
    @test norm((f + g) - h, Inf) < 10 * eps()

    # The function form (strings, as in MATLAB's chebvar('x', '[0 1]')):
    x, y = chebvar("x", "y", "[0 1]")
    @test x.domain == [0, 1] && y.domain == [0, 1]
    @test norm(x - chebfun(x -> x, [0, 1]), Inf) == 0
end
