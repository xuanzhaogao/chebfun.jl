# Port of tests/chebfun/test_getValuesAtBreakpoints.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra
using ChebfunCore: vscale

@testset "chebfun/getValuesAtBreakpoints" begin
    pref = chebfunpref()

    f = chebfun(x -> x, [-1, 0, 0.5, 1])
    tol = eps()
    vals = chebfun_getValuesAtBreakpoints(f.funs, f.domain)
    err = abs.(vals .- f.domain)
    @test all(err .< tol)

    vals = chebfun_getValuesAtBreakpoints(f.funs, f.domain, Any[x -> x, x -> x, 1])
    err = abs.(vals .- f.domain)
    @test all(err .< tol)

    @test all(vec(chebfun_getValuesAtBreakpoints(f.funs, f.domain, x -> x + 100 * (x == 0))) .==
              [-1, 100, 0.5, 1])

    @test all(vec(chebfun_getValuesAtBreakpoints(f.funs, f.domain, sign)) .== [-1, 0, 1, 1])

    #% piecewise smooth chebfun: smoothfun + singfun & splitting off:

    # define the domain:
    dom = [-2, -1, 0, 1]

    op1 = x -> sin(x)
    op2 = x -> 1 / ((1 + x)^0.5)
    op3 = x -> x + 1
    op = [op1, op2, op3]
    f = chebfun(op, dom, "exps", [0, 0, -0.5, 0, 0, 0])
    vals = chebfun_getValuesAtBreakpoints(f.funs)
    vals_exact = [op1(dom[1]), Inf, (op2(dom[3]) + op3(dom[3])) / 2, op3(dom[end])]
    @test (norm(vals[[1, 3, 4]] - vals_exact[[1, 3, 4]], Inf) <
           1e1 * eps() * norm(vals_exact[[1, 3, 4]], Inf)) && (vals[2] == Inf)

    #% Test for function defined on unbounded domain:

    # define the domain:
    dom = [-2, 0, Inf]

    op1 = x -> exp(x) - x
    # (MATLAB's sin(Inf) is NaN; Julia's throws a DomainError.)
    msin(x) = isinf(x) ? NaN : sin(x)
    op2 = x -> 0.75 + msin(10 * x) / exp(x)
    op = [op1, op2]
    f = chebfun(op, dom)
    vals = chebfun_getValuesAtBreakpoints(f.funs)
    vals_exact = [op1(dom[1]); (op1(dom[2]) + op2(dom[2])) / 2; 0.75]
    @test norm(vec(vals) - vals_exact, Inf) < 1e3 * eps() * vscale(f)
end
