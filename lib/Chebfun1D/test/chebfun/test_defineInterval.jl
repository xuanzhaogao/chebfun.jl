# Port of tests/chebfun/test_defineInterval.m
#
# MATLAB f{a, b} = g -> subsasgn(f, "{}", (a, b), g).
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: vscale

@testset "chebfun/defineInterval" begin
    pref = chebfunpref()

    # Test a scalar-valued CHEBFUN object:
    f = chebfun(x -> x, [-1, 0, 1], pref)
    # Use DEFINEINTERVAL:
    f = defineInterval(f, [0, 0.5], 1)
    @test all(f.domain .== [-1, 0, 0.5, 1]) && feval(f, 0.25) == 1
    # Use SUBSASGN:
    f = subsasgn(f, "{}", (-0.5, 0), 2)
    @test all(f.domain .== [-1, -0.5, 0, 0.5, 1]) && feval(f, -0.25) == 2

    # Test an array-valued CHEBFUN object:
    f = chebfun(x -> [x, x], [-1, 0, 1], pref)
    # Use DEFINEINTERVAL:
    f = defineInterval(f, [0, 0.5], [1 2])
    @test all(f.domain .== [-1, 0, 0.5, 1]) && all(feval(f, 0.25) .== [1 2])
    # Use SUBSASGN:
    f = subsasgn(f, "{}", (-0.5, 0), [2 3])
    @test all(f.domain .== [-1, -0.5, 0, 0.5, 1]) && all(feval(f, -0.25) .== [2 3])

    # Test an array-valued CHEBFUN object (scalar expansion):
    f = chebfun(x -> [x, x], [-1, 1], pref)
    # Use DEFINEINTERVAL:
    f = defineInterval(f, [0, 0.5], 1)
    @test all(f.domain .== [-1, 0, 0.5, 1]) && all(feval(f, 0.25) .== 1)
    # Use SUBSASGN:
    f = subsasgn(f, "{}", (-0.5, 0), -1)
    @test all(f.domain .== [-1, -0.5, 0, 0.5, 1]) && all(feval(f, -0.25) .== -1)

    # Test an array-valued CHEBFUN object (additional breaks):
    f = chebfun(x -> [x, x], [-1, 1], pref)
    # Use DEFINEINTERVAL:
    f = defineInterval(f, [0, 0.25, 0.5], 1)
    @test all(f.domain .== [-1, 0, 0.25, 0.5, 1]) && all(feval(f, 0.125) .== 1)
    # Use SUBSASGN:
    f = subsasgn(f, "{}", (-0.5, -0.1, 0), -1)
    @test all(f.domain .== [-1, -0.5, -0.1, 0, 0.25, 0.5, 1]) && all(feval(f, -0.125) .== -1)

    # Test an scalar-valued CHEBFUN object redefined by a CHEBFUN.
    f = chebfun(x -> x, [-1, 1], pref)
    g = chebfun(x -> sin(x), [-0.5, 0, 0.75], pref)
    # Use DEFINEINTERVAL:
    f = defineInterval(f, [-0.5, 0.25], g)
    @test all(f.domain .== [-1, -0.5, 0, 0.25, 1]) &&
          norm(feval(f, 0.125) - sin(0.125)) < 10 * eps() &&
          norm(feval(f, 0.625) - 0.625) < 10 * eps()
    # Use SUBSASGN:
    f = subsasgn(f, "{}", (-0.5, 0.25), g)
    @test all(f.domain .== [-1, -0.5, 0, 0.25, 1]) &&
          norm(feval(f, 0.125) - sin(0.125)) < 10 * eps() &&
          norm(feval(f, 0.625) - 0.625) < 10 * eps()

    # Test an array-valued CHEBFUN object redefined by a CHEBFUN.
    f = chebfun(x -> [x, -x], [-1, 0, 1], pref)
    g = chebfun(x -> [-2x, 2x], [-0.5, 0.5], pref)
    # Use DEFINEINTERVAL:
    f = defineInterval(f, [-0.5, 0.5], g)
    @test norm(feval(f, 0.25) - [-0.5 0.5]) < 10 * eps()
    # Use SUBSASGN:
    f = subsasgn(f, "{}", (-0.5, 0.5), g)
    @test norm(feval(f, 0.25) - [-0.5 0.5]) < 10 * eps()

    # Test removal:
    f = chebfun(x -> x, pref)
    f = defineInterval(f, [-0.5, 0.5], Float64[])
    @test all(f.domain .== [-1, -0.5, 0])
    f = chebfun(x -> x, pref)
    f = defineInterval(f, [0.5, 1], Float64[])
    @test all(f.domain .== [-1, 0.5])
    f = chebfun(x -> x, pref)
    f = defineInterval(f, [-1, 0.25], Float64[])
    @test all(f.domain .== [0.25, 1])

    #% Test on singular function: piecewise smooth chebfun

    # define the domain:
    dom = [-2, -1, 0, 1]

    op1 = x -> sin(x)
    op2 = x -> 1 / ((1 + x)^0.5)
    op3 = x -> x + 1
    op4 = x -> sin(20 * x) / ((-0.5 - x)^1.5)
    op = [op1, op2, op3]
    f = chebfun(op, dom, "exps", [0, 0, -0.5, 0, 0, 0])
    g = chebfun(op4, [-0.8, -0.5], "exps", [0, -1.5])
    h = defineInterval(f, [-0.3, -0.1], 1)
    h = subsasgn(h, "{}", (-0.8, -0.5), g)

    # check values:
    @test all(h.domain .== [-2, -1, -0.8, -0.5, -0.3, -0.1, 0, 1])
    @test norm(feval(h, -0.6) - op4(-0.6)) < 1e2 * eps() * get(g, "vscale")
    @test norm(feval(h, -0.25) - 1) < 1e1 * eps()

    #% Test for function defined on unbounded domain:

    # define the domain:
    dom = [-2, 0, Inf]
    domCheck = [-2, -1, 1, 100]

    # Generate a few random points to use as test values:
    x1 = Base.diff(domCheck[1:2])[1] .* rand(100) .+ domCheck[1]
    x2 = Base.diff(domCheck[3:4])[1] .* rand(100) .+ domCheck[3]
    x3 = Base.diff(domCheck[2:3])[1] .* rand(100) .+ domCheck[2]

    op1 = x -> exp(x) - x
    # (MATLAB's sin(Inf) is NaN; Julia's throws a DomainError.)
    msin(x) = isinf(x) ? NaN : sin(x)
    op2 = x -> 0.75 + msin(10 * x) / exp(x)
    op3 = x -> cos(x)^2
    op = [op1, op2]
    f = chebfun(op, dom)
    g = chebfun(op3, [-1, 1])
    h = defineInterval(f, [-1, 1], g)
    hVals1 = feval(h, x1)
    hVals2 = feval(h, x2)
    hVals3 = feval(h, x3)
    hExact1 = op1.(x1)
    hExact2 = op2.(x2)
    hExact3 = op3.(x3)
    err1 = norm(hVals1 - hExact1, Inf)
    err2 = norm(hVals2 - hExact2, Inf)
    err3 = norm(hVals3 - hExact3, Inf)
    tol = 2e1 * eps() * vscale(h)

    # check values:
    @test all(h.domain .== [-2, -1, 1, Inf])
    @test err1 < tol
    @test err2 < tol
    @test err3 < tol
end
