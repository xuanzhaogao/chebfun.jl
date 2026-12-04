# Port of tests/chebfun/test_iszero.m
using ChebfunCore, Chebfun1D, Test

@testset "chebfun/iszero" begin
    pref = chebfunpref()

    # Test scalars:
    f = chebfun(0, pref)
    @test iszero(f)

    f = chebfun([], pref)
    @test iszero(f)

    f = chebfun(2, pref)
    @test !iszero(f)

    # Test piecewise domains:
    f = chebfun(0, [-1, 0, 1], pref)
    @test iszero(f)

    f = chebfun([], [-1, 0, 1], pref)
    @test iszero(f)

    # (MATLAB cell inputs {0, 1} -> Any[0, 1].)
    f = chebfun(Any[0, 1], [-1, 0, 1], pref)
    @test !iszero(f)

    f = chebfun(Any[1, 0], [-1, 0, 1], pref)
    @test !iszero(f)

    # Test arrays:
    f = chebfun([0 0], pref)
    @test all(iszero(f))

    f = chebfun([0 1], pref)
    @test all(iszero(f) .== [1 0])

    ## Test on singular function:
    dom = [-2, 7]
    pow = -1.64
    f = chebfun(x -> sin(100x) * (x - dom[1])^pow, dom, "exps", [pow, 0], "splitting", "on")
    @test !iszero(f)

    ## Test for functions defined on unbounded domain:

    # Set the domain:
    dom = [-Inf, Inf]

    # Blow-up function:
    op = x -> x^2 * (1 - exp(-x^2))
    f = chebfun(op, dom, "exps", [2, 2])
    @test !iszero(f)

    # Function defined on [0 Inf]:

    # Specify the domain:
    dom = [0, Inf]

    # (MATLAB sin(Inf) = NaN; Julia throws a DomainError.)
    op = x -> 0.75 + (isfinite(x) ? sin(10x) : NaN) / exp(x)
    f = chebfun(op, dom, "splitting", "on")
    @test !iszero(f)

    # Function defined on [0 Inf]:

    # Set the domain:
    dom = [-Inf, -3 * pi]

    # Blow-up function:
    op = x -> x * (5 + exp(x^3)) / (dom[2] - x)
    f = chebfun(op, dom, "exps", [0, -1])
    @test !iszero(f)

    # Zero function:
    f = chebfun(x -> 0 * x, dom)
    @test iszero(f)
end
