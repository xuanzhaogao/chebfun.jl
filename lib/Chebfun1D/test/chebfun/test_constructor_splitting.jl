# Port of tests/chebfun/test_constructor_splitting.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: vscale, linspace, evalop, mnorm, msqrt

@testset "chebfun/constructor_splitting" begin
    # Grab some preferences:
    pref = chebfunpref()

    seedRNG(6178)
    tol = 1e9

    # (The constructor samples slightly outside the domain, e.g. at
    # 1 + eps for SQRT(1-X), as MATLAB does; MATLAB's sqrt then returns a
    # complex number.  msqrt has the MATLAB semantics.)

    # Test SQRT(X) on [0 1]:
    F1 = msqrt
    f1 = chebfun(F1, [0, 1], pref, "splitting", "on", "blowup", "off")
    xx1 = linspace(f1.domain[1] + eps(), f1.domain[end] - eps(), 100)
    @test norm(feval(f1, xx1) .- F1.(xx1), Inf) < tol * maximum(eps() .* vscale(f1))

    # Test SQRT(1-X) on [0 1]:
    F2 = x -> msqrt(1 - x)
    f2 = chebfun(F2, [0, 1], pref, "splitting", "on", "blowup", "off")
    xx2 = linspace(f2.domain[1] + eps(), f2.domain[end] - eps(), 100)
    @test norm(feval(f2, xx2) .- F2.(xx2), Inf) < tol * maximum(eps() .* vscale(f2))

    # Test SQRT(1-X^2) on [-1 1]:
    F3 = x -> msqrt(1 - x^2)
    f3 = chebfun(F3, [-1, 1], pref, "splitting", "on", "blowup", "off")
    xx3 = linspace(f3.domain[1] + eps(), f3.domain[end] - eps(), 100)
    @test norm(feval(f3, xx3) .- F3.(xx3), Inf) < tol * maximum(eps() .* vscale(f3))

    # Test array-valued construction.  (Check for GitHub Issue #4.)
    # (MATLAB evaluates at a row of points and compares 1 x 200 rows; here the
    # values are 100 x 2 matrices.  The infinity norm of the row in MATLAB is
    # the largest entry.)
    F4 = x -> [sin(x), sign(x)]
    f4 = chebfun(F4, [-1, 1], pref, "splitting", "on", "blowup", "off")
    xx4 = linspace(f4.domain[1] + eps(), f4.domain[end] - eps(), 100)
    @test length(f4.domain) == 3 && (norm(f4.domain .- [-1, 0, 1], Inf) < 10 * eps()) &&
          (norm(feval(f4, xx4) .- evalop(F4, xx4), Inf) < tol * maximum(eps() .* vscale(f4)))

    # Check for issue with call to merge on a function with multiple
    # breakpoints.
    F5 = x -> sign(x - 0.1) * abs(x + 0.2) * sin(3 * x)
    f5 = chebfun(F5, [-1, 1], pref, "splitting", "on", "blowup", "off")
    xx5 = linspace(f5.domain[1] + eps(), f5.domain[end] - eps(), 100)
    @test length(f5.domain) == 4 && (norm(f5.domain .- [-1, -0.2, 0.1, 1], Inf) < 10 * eps()) &&
          (norm(feval(f5, xx5) .- F5.(xx5), Inf) < tol * maximum(eps() .* vscale(f5)))

    ## Test a logical function:
    # (heaviside, minus and norm are owned by the arith / calculus groups.)
    @testset "logical function" begin
        f = chebfun(x -> x > 0, [-1, 1], "splitting", "on", pref)
        x = chebfun("x", [-1, 1], pref)
        h = heaviside(x)
        @test norm(f - h) < 10 * eps()
    end

    # Test use of breakpoint detection in conjunction with construction from a
    # cell array of function handles. (See issue #1151 on GitHub.)
    f = chebfun(Any[x -> abs(x - 0.25), 0], [0, 0.5, 1], "splitting", "on")
    xx1 = linspace(0 + eps(), 0.5 - eps(), 20)
    err1 = norm(feval(f, xx1) .- abs.(xx1 .- 0.25), Inf)
    xx2 = linspace(0.5 + eps(), 1 - eps(), 20)
    err2 = norm(feval(f, xx2), Inf)
    tol = 10 * vscale(f) * eps()
    @test max(err1, err2) < tol

    ## Test for function defined on unbounded domain:

    # Function defined on [0 Inf]:

    # Specify the domain:
    dom = [0, Inf]
    domCheck = [0, 100]

    # Generate a few random points to use as test values:
    x = diff(domCheck)[1] .* rand(100) .+ domCheck[1]

    # (The op is sampled at x = Inf, where MATLAB's sin returns NaN; Julia's
    # sin throws a DomainError.  msin has the MATLAB semantics.)
    msin(x) = isinf(x) ? NaN : sin(x)
    op = x -> 0.75 + msin(10 * x) / exp(x)
    f = chebfun(op, dom, "splitting", "on")
    x = sort(x)
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals .- fExact
    @test norm(err, Inf) < 1e6 * eps() * vscale(f)

    ## Test SPLITTING ON with BLOWUP == 1:
    op = x -> tan(x)
    f = chebfun(op, [-4, 4], "splitting", "on", "blowup", 1)

    # Specify the domain:
    dom = [-4, -pi / 2, pi / 2, 4]

    # Generate random points to use as test values:
    x1 = diff(dom[1:2])[1] .* rand(100) .+ dom[1]
    x2 = diff(dom[2:3])[1] .* rand(100) .+ dom[2]
    x3 = diff(dom[3:4])[1] .* rand(100) .+ dom[3]

    err1 = op.(x1) .- f(x1)
    err2 = op.(x2) .- f(x2)
    err3 = op.(x3) .- f(x3)

    err = [err1; err2; err3]
    @test norm(err, Inf) < 1e5 * eps() * vscale(f)

    ## Test for splitting on + unbndfun:

    op = x -> (msin(100 * x) / exp(x^2) + 1) * (x^2)
    dom = [-Inf, Inf]
    dom_test = [-200, 200]
    x = diff(dom_test)[1] .* rand(100) .+ dom_test[1]
    f = chebfun(op, dom, "exps", [2 2], "splitting", "on")
    vals = f(x)
    exact = op.(x)
    @test norm(vals .- exact, Inf) < 1e5 * eps() * vscale(f)

    # (The commented-out tests of the MATLAB file, X*LOG(X) etc., are not
    # ported.)
end
