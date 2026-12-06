# Port of tests/chebfun/test_addBreaksAtRoots.m
#
# addBreaksAtRoots uses roots() of the calculus group.
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: vscale, mpower

@testset "chebfun/addBreaksAtRoots" begin
    # The reference 1 - exp(-x^2) loses accuracy at random points near zero.
    Random.seed!(0)
    pref = chebfunpref()

    #%
    # Test that pointValues are exactly zero at the new roots.
    # Scalar:
    f = chebfun(x -> sin(x) - 0.5, pref)
    g = addBreaksAtRoots(f)
    @test g.pointValues[2] == 0

    # Array-valued:
    f = chebfun(x -> [sin(x), sin(x) - 0.5], pref)
    g = addBreaksAtRoots(f)
    @test g.pointValues[2, 1] == 0 && g.pointValues[3, 2] == 0

    #% piecewise smooth chebfun: smoothfun + singfun & splitting off.

    # define the domain:
    dom = [-2, 7]
    domCheck = [dom[1] + 0.1, dom[2] - 0.1]

    pow1 = -0.5
    pow2 = -1.2
    # (complex for x < 7, as in MATLAB: mpower)
    op = x -> cos(40 * x) * mpower(x - dom[1], pow1) * mpower(x - dom[2], pow2)
    f = chebfun(op, dom, "exps", [pow1, pow2], "splitting", "off")
    g = addBreaksAtRoots(f)

    # check values:

    # Generate a few random points to use as test values:
    x = Base.diff(domCheck)[1] .* rand(100) .+ domCheck[1]

    vals_g = feval(g, x)
    vals_check = op.(x)
    err = vals_g - vals_check
    r_exact = ((collect(-25:88) .+ 1 / 2) .* pi ./ 40)
    @test (norm(err, Inf) < 1e4 * eps() * norm(vals_check, Inf)) &&
          (norm([dom[1]; r_exact; dom[2]] - g.domain, Inf) < 1e4 * eps() * norm(r_exact, Inf))

    #% Tests for functions defined on unbounded domain:

    # Functions on [-inf inf]:

    # Set the domain:
    dom = [-Inf, Inf]
    domCheck = [-1e2, 1e2]

    # Generate a few random points to use as test values:
    x = Base.diff(domCheck)[1] .* rand(100) .+ domCheck[1]

    op = x -> (1 - exp(-x^2)) / x
    f = chebfun(op, dom)
    g = addBreaksAtRoots(f)
    rExact = 0
    vals_g = feval(g, x)
    vals_check = op.(x)
    err = vals_g - vals_check
    @test (norm(err, Inf) < 1e2 * eps() * vscale(f)) &&
          (norm(rExact .- g.domain[2:end-1], Inf) < 1e2 * eps() * vscale(f))

    # Blow-up function:
    op = x -> x^2 * (1 - exp(-x^2)) - 2
    f = chebfun(op, dom, "exps", [2, 2])
    g = addBreaksAtRoots(f)
    rExact = [-1.4962104914103104707, 1.4962104914103104707]
    vals_g = feval(g, x)
    vals_check = op.(x)
    err = vals_g - vals_check
    @test (norm(err, Inf) < 1e7 * eps() * vscale(f)) &&
          (norm(rExact - g.domain[2:end-1], Inf) < 1e5 * eps() * vscale(f))

    # Functions on [a inf]:

    dom = [0, Inf]
    domCheck = [0, 100]

    # Generate a few random points to use as test values:
    x = Base.diff(domCheck)[1] .* rand(100) .+ domCheck[1]

    # (MATLAB's sin(Inf) is NaN; Julia's throws a DomainError.)
    msin(x) = isinf(x) ? NaN : sin(x)
    op = x -> 0.15 + msin(10 * x) / exp(x)
    f = chebfun(op, dom)
    g = addBreaksAtRoots(f)
    rExact = [0.33529141416564289113,
              0.60061694515161002799,
              0.98375750309184861332,
              1.2042605667187311146,
              1.6619482204330474390,
              1.7760894757659030239]
    vals_g = feval(g, x)
    vals_check = op.(x)
    err1 = norm(vals_g - vals_check, Inf)
    tol1 = 1e2 * eps() * vscale(f)
    err2 = norm(rExact - g.domain[2:end-1], Inf)
    tol2 = 1e2 * eps() * vscale(f)
    @test (err1 < tol1) && (err2 < tol2)
end
