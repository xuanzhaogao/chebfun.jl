# Port of tests/chebfun/test_truncate.m
#
# truncate() uses chebcoeffs/trigcoeffs of the calculus group, and sign() of
# the arith group.
using ChebfunCore, Chebfun1D, Test, LinearAlgebra

@testset "chebfun/truncate" begin
    pref = chebfunpref()

    #% Test truncate():
    x = chebfun("x", pref)
    f = sign(x)
    g = truncate(f, 10)
    @test length(g) == 10
    c = chebcoeffs(g)
    @test abs(c[end] - 4 / (9 * pi)) < 10 * eps()

    #% Test 'trunc' flag:
    G = chebfun(x -> sign(x), "trunc", 10, pref)
    @test length(g) == 10
    @test norm(g - G, Inf) < 10 * eps()
    c = chebcoeffs(g)
    @test abs(c[end] - 4 / (9 * pi)) < 10 * eps()

    #% Test trig-based:
    f = chebfun(x -> exp(sin(pi * x)), "trig", pref)
    g = truncate(f, 10)
    @test length(g) == 10
    tech = get(g.funs[1], "tech")
    @test tech === TrigTech

    #% Test trig-based on a non-standard interval:
    f = chebfun("exp(sin(t))", [0, 2 * pi])
    p = chebfun(f, "trunc", 31, "trig")
    @test all(domain(p) .== [0, 2 * pi])
    @test norm(f - p) < 100 * eps()
end
