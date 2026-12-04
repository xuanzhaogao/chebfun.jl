# Port of tests/chebfun/test_isempty.m
using ChebfunCore, Chebfun1D, Test

@testset "chebfun/isempty" begin
    pref = chebfunpref()

    f = chebfun()
    @test isempty(f)

    f = chebfun([])
    @test isempty(f)

    f = chebfun(sin, 0)
    @test isempty(f)

    f = chebfun([], [-2, 2], pref)
    @test isempty(f)

    f = chebfun([], [pi, 42], pref)
    @test isempty(f)

    f = chebfun(sin)
    @test !isempty(f)

    f = chebfun(sin, [-2, 2], pref)
    @test !isempty(f)

    f = chebfun(sin, [-2, 2], 1)
    @test !isempty(f)

    x = chebfun(x -> x)
    f = [x abs(x)]
    @test !isempty(f)

    dom = [-2, 7]
    pow = -1.64
    f = chebfun(x -> (x - dom[1])^pow, dom, "exps", [pow, 0], "splitting", "on")
    @test !isempty(f)

    ## Tests for functions defined on unbounded domain:

    # Functions on [-inf inf]:

    # Set the domain:
    dom = [-Inf, Inf]

    op = x -> (1 - exp(-x^2)) / x
    f = chebfun(op, dom)
    @test !isempty(f)

    # Blow-up function:
    op = x -> x^2 * (1 - exp(-x^2))
    f = chebfun(op, dom, "exps", [2, 2])
    @test !isempty(f)

    ## Functions on [-inf b]:

    # Set the domain:
    dom = [-Inf, -3 * pi]

    # Array-valued function:
    op = x -> [exp(x), x * exp(x), (1 - exp(x)) / x]
    f = chebfun(op, dom)
    @test !isempty(f)
end
