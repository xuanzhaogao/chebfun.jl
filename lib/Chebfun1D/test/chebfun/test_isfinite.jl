# Port of tests/chebfun/test_isfinite.m
using ChebfunCore, Chebfun1D, Test

@testset "chebfun/isfinite" begin
    # Get preferences.
    pref = chebfunpref()

    # Test finite scalar function.
    f = chebfun(x -> sin(x))
    @test isfinite(f)

    # Test finite array-valued function.
    f = chebfun(x -> [sin(x), cos(x)])
    @test isfinite(f)

    # Test on function with infinite breakpoint value.
    # [TODO]:  Test with a less artificial example.
    f = copy(f)
    pv = copy(f.pointValues)
    pv[1, 1] = Inf
    f.pointValues = pv
    @test !isfinite(f)

    ## Test on singular function:
    dom = [-2, 7]
    pow = -1.64
    f = chebfun(x -> sin(100x) * (x - dom[1])^pow, dom, "exps", [pow, 0], "splitting", "on")
    @test !isfinite(f)

    ## Test for functions defined on unbounded domain:

    # Function defined on [0 Inf]:

    # Specify the domain:
    dom = [0, Inf]

    # (MATLAB sin(Inf) = NaN; Julia throws a DomainError.)
    op = x -> 0.75 + (isfinite(x) ? sin(10x) : NaN) / exp(x)
    f = chebfun(op, dom, "splitting", "on")
    @test isfinite(f)

    # Function defined on [0 Inf]:

    # Set the domain:
    dom = [-Inf, -3 * pi]

    # Blow-up function:
    op = x -> x * (5 + exp(x^3)) / (dom[2] - x)
    f = chebfun(op, dom, "exps", [0, -1])
    @test !isfinite(f)
end
