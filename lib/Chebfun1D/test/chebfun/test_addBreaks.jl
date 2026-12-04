# Port of tests/chebfun/test_addBreaks.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: vscale

@testset "chebfun/addBreaks" begin
    pref = chebfunpref()

    # Generate a few random points to use as test values.
    seedRNG(6178)
    x = 2 .* rand(100) .- 1

    # Test a scalar chebfun.
    f = chebfun(x -> sin(x), [-1, -0.5, 0, 0.5, 1], pref)
    g = addBreaks(f, [-0.25, 0.25])
    @test isequal(g.domain, [-1, -0.5, -0.25, 0, 0.25, 0.5, 1]) &&
          (norm(feval(f, x) - feval(g, x), Inf) < 10 * vscale(f) * eps())

    # Test an array-valued chebfun.
    f = chebfun(x -> [sin(x) cos(x) exp(x)], [-1, -0.5, 0, 0.5, 1], pref)
    g = addBreaks(f, [-0.25, 0.25])
    err = feval(f, x) - feval(g, x)
    @test isequal(g.domain, [-1, -0.5, -0.25, 0, 0.25, 0.5, 1]) &&
          (norm(vec(err), Inf) < 10 * maximum(vscale(f)) * eps())
end
