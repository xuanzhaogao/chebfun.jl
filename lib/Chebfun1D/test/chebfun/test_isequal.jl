# Port of tests/chebfun/test_isequal.m
using ChebfunCore, Chebfun1D, Test

@testset "chebfun/isequal" begin
    # Get preferences.
    pref = chebfunpref()
    pref.splitting = true

    # Check empty case.
    f = chebfun()
    @test isequal(f, f)

    # Check self equality.
    f = chebfun(x -> sin(x) * abs(x - 0.1), [-1, 1], pref)
    @test isequal(f, f)

    # Check inequality for chebfuns with different row/column orientation.
    @test !isequal(f, transpose(f))

    # Check inequality for chebfuns of different dimensions.
    g = chebfun(x -> sin(x), [-1, 1], pref)
    @test !isequal(f, g)

    g = chebfun(x -> [sin(x) * abs(x - 0.1), cos(x)], [-1, 1], pref)
    @test !isequal(f, g)

    # Check inequality for chebfuns with different domains.
    g = chebfun(x -> sin(x) * abs(x - 0.1), [-1 + eps(), 1 + eps()], pref)
    @test !isequal(f, g)

    # Check inequality for chebfuns built from different functions.
    g = chebfun(x -> sin(x) * abs(x - 0.1) + eps(), [-1, 1], pref)
    @test !isequal(f, g)

    ## Test on singular function:
    dom = [-2, 7]
    pow = -1.64
    f = chebfun(x -> sin(100x) * (x - dom[1])^pow, dom, "exps", [pow, 0], "splitting", "on")
    g = chebfun(x -> sin(100x) * (x - dom[1])^pow, dom, "exps", [pow, 0], "splitting", "off")
    # (In the MATLAB test this result is overwritten by pass(8) below.)
    @test !isequal(f, g)

    ## Tests for functions defined on unbounded domain:

    # Functions on [-inf inf]:

    # Set the domain:
    dom = [-Inf, Inf]

    op = x -> (1 - exp(-x^2)) / x
    f = chebfun(op, dom)
    @test isequal(f, f)

    # Blow-up function:
    op = x -> x^2 * (1 - exp(-x^2))
    g = chebfun(op, dom, "exps", [2, 2])
    @test !isequal(f, g)
    @test !isequal(g, f)

    ## Functions on [-inf b]:

    # Set the domain:
    dom = [-Inf, -3 * pi]

    # Array-valued function:
    op = x -> [exp(x), x * exp(x), (1 - exp(x)) / x]
    f = chebfun(op, dom)
    @test isequal(f, f)
end
