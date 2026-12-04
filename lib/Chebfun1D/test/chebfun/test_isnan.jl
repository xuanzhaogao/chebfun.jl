# Port of tests/chebfun/test_isnan.m
using ChebfunCore, Chebfun1D, Test

@testset "chebfun/isnan" begin
    # Get preferences.
    pref = chebfunpref()

    # Check empty case.
    @test !isnan(chebfun())

    # Check clearly non-NaN cases.
    f = chebfun(x -> sin(x), [-1, -0.5, 0, 0.5, 1], pref)
    @test !isnan(f)
    g = chebfun(x -> [sin(x), cos(x), exp(x)], [-1, -0.5, 0, 0.5, 1], pref)
    @test !isnan(g)

    # Check NaN pointValues values.
    f = copy(f)
    pv = copy(f.pointValues)
    pv[2, 1] = NaN
    f.pointValues = pv
    @test isnan(f)

    # Check a case with a NaN fun.  This is an artificial construction, but
    # it's the only way to do this at the moment.
    nanfun = chebtech2(NaN)
    funs = copy(f.funs)
    fun2 = copy(funs[2])
    fun2.onefun = nanfun
    funs[2] = fun2
    f.funs = funs
    @test isnan(f)

    ## Test on singular function:
    dom = [-2, 7]
    pow = -1.64
    f = chebfun(x -> sin(100x) * (x - dom[1])^pow, dom, "exps", [pow, 0], "splitting", "on")
    @test !isnan(f)

    ## Test for function defined on unbounded domain:

    # Function defined on [0 Inf]:

    # Specify the domain:
    dom = [0, Inf]

    # (MATLAB sin(Inf) = NaN; Julia throws a DomainError.)
    op = x -> 0.75 + (isfinite(x) ? sin(10x) : NaN) / exp(x)
    f = chebfun(op, dom, "splitting", "on")
    @test !isnan(f)

    # Function defined on [0 Inf]:

    # Set the domain:
    dom = [-Inf, -3 * pi]

    # Blow-up function:
    op = x -> x * (5 + exp(x^3)) / (dom[2] - x)
    f = chebfun(op, dom, "exps", [0, -1])
    @test !isnan(f)
end
