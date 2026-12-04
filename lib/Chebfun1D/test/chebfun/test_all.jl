# Port of tests/chebfun/test_all.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions

@testset "chebfun/all" begin
    pref = chebfunpref()

    # Test scalar valued chebfuns.
    f = chebfun(x -> sin(x), [-1, -0.5, 0, 0.5, 1], pref)
    @test !all(f)                                               # pass(1)

    f = chebfun(x -> sin(x - 0.1), [-1, -0.5, 0, 0.5, 1], pref)
    @test !all(f)                                               # pass(2)

    f = chebfun(x -> exp(2 * pi * im * x), [-1, -0.5, 0, 0.5, 1], pref)
    @test all(f)                                                # pass(3)

    # Test array-valued chebfun.
    f = chebfun(x -> [sin(x), sin(x - 0.1), exp(2 * pi * im * x)], [-1, -0.5, 0, 0.5, 1], pref)
    @test vec(all(f)) == [false, false, true]                   # pass(4)

    # Test on SINGFUN:
    f = chebfun(x -> sin(x) / (x + 1), "exps", [-1, 0])
    @test !all(f)                                               # pass(5)

    # Test for function defined on unbounded domain:

    # Blowing-up functions on [-inf inf]:

    # Set the domain:
    dom = [-Inf, Inf]

    op = x -> x^2 * (1 - exp(-x^2)) + 3
    f = chebfun(op, dom, "exps", [2, 2])
    @test all(f)                                                # pass(6)
end
