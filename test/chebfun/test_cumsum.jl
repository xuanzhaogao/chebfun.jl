# Port of tests/chebfun/test_cumsum.m
using Chebfun, Test, LinearAlgebra, Random, SpecialFunctions
using Chebfun: msqrt

@testset "chebfun/cumsum" begin
    pref = chebfunpref()

    # Generate a few random points in [-1 1] to use as test values.
    seedRNG(7681)
    xr = 2 .* rand(1000) .- 1

    # Check empty case.
    @test isempty(cumsum(chebfun()))

    ## Check an example with breakpoints but no impulses.
    f1 = chebfun(cos, [-1, -0.5, 0.5, 1], pref)
    If1 = cumsum(f1)
    If1_exact = x -> sin(x) - sin(-1)
    @test norm(feval(If1, xr) - If1_exact.(xr), Inf) < 10 * vscale(If1) * eps()

    ## Check behavior for row chebfuns.
    # needs struct: transpose
    @test_broken begin
        f1t = transpose(f1)
        If1t = cumsum(f1t)
        If1t_exact = x -> sin(x) - sin(-1)
        norm(feval(If1t, xr) - permutedims(If1t_exact.(xr)), Inf) < 10 * vscale(If1t) * eps()
    end

    ## Check behavior for array-valued chebfuns.
    f3 = chebfun(x -> [cos(x), -sin(x), exp(x)], [-1, -0.5, 0.5, 1], pref)
    If3 = cumsum(f3)
    If3_exact = x -> [sin.(x) cos.(x) exp.(x)] .- [sin(-1) cos(-1) exp(-1)]
    # needs struct: scalar vscale(f) of an array-valued chebfun
    @test_broken maximum(abs.(feval(If3, xr) - If3_exact(xr))) < 10 * vscale(If3) * eps()

    # needs struct: transpose, scalar vscale
    @test_broken begin
        f3t = transpose(f3)
        If3t = cumsum(f3t)
        maximum(abs.(feval(If3t, xr) - permutedims(If3_exact(xr)))) < 10 * vscale(If3t) * eps()
    end

    f4 = chebfun(x -> [cos(x), -sin(x)], [-1, -0.5, 0.5, 1], pref)
    If4 = cumsum(f4)
    function test_If4(x)
        y = [zeros(size(x)) zeros(size(x))]
        int1 = (-1 .< x) .& (x .< -0.5)
        int2 = (-0.5 .< x) .& (x .< 1)
        y[int1, 1] = sin.(x[int1])
        y[int1, 2] = cos.(x[int1])
        y[int2, 1] = sin.(x[int2])
        y[int2, 2] = cos.(x[int2])
        return y .- [sin(-1) cos(-1)]
    end
    # needs struct: scalar vscale
    @test_broken maximum(abs.(feval(If4, xr) - test_If4(xr))) < 10 * vscale(If4) * eps()

    # Check second argument.
    I2f1 = cumsum(f1, 2)
    I2f1_exact = x -> -cos(x) - sin(-1) * x - (-cos(-1) - sin(-1) * -1)
    @test norm(feval(I2f1, xr) - I2f1_exact.(xr), Inf) < 10 * vscale(I2f1) * eps()

    # Check second argument.
    I2f1 = cumsum(f1, 2)
    @test norm(feval(I2f1, xr) - I2f1_exact.(xr), Inf) < 10 * vscale(I2f1) * eps()

    I2f3 = cumsum(f3, 2)
    I2f3_exact = x -> [-cos.(x) sin.(x) exp.(x)] .- [sin(-1) .* x cos(-1) .* x exp(-1) .* x] .-
                      [(-cos(-1) - sin(-1) * -1) (sin(-1) - cos(-1) * -1) (exp(-1) - exp(-1) * -1)]
    # needs struct: scalar vscale
    @test_broken maximum(abs.(feval(I2f3, xr) - I2f3_exact(xr))) < 10 * vscale(I2f3) * eps()

    ## Test on singular function:
    dom = [-2, 7]

    # Generate a few random points to use as test values.
    seedRNG(6178)
    x = (dom[2] - dom[1]) .* rand(100) .+ dom[1]

    pow = -1.64
    op = x -> (x - dom[1])^pow
    f = chebfun(op, dom, "exps", [pow, 0])
    g = cumsum(f)
    vals_g = feval(g, x)
    g_exact = x -> (x - dom[1])^(pow + 1) / (pow + 1)
    vals_exact = g_exact.(x)
    err = vals_g - vals_exact
    @test norm(err, Inf) < 1e4 * eps() * norm(vals_exact, Inf)

    ## piecewise smooth chebfun: smoothfun + singfun & splitting off:
    dom = [-2, -1, 0, 1]
    op1 = x -> sin(x)
    op2 = x -> 1 / ((1 + x)^0.5)
    op3 = x -> x + 1
    opi1 = x -> cos(-2) - cos(x)
    opi2 = x -> 2 * ((1 + x)^0.5)
    opi3 = x -> x^2 / 2 + x + opi2(0)

    op = Any[op1, op2, op3]
    opi = [opi1, opi2, opi3]
    f = chebfun(op, dom, "exps", [0, 0, -0.5, 0, 0, 0])

    # We temporarily disable this warning:
    warning_off("CHEBFUN:SINGFUN:plus:exponentDiff")
    g = cumsum(f)
    warning_on("CHEBFUN:SINGFUN:plus:exponentDiff")

    # check values:
    result = falses(3)
    for j in 1:3
        curDom = dom[j:j+1]
        x = (curDom[2] - curDom[1]) .* rand(100) .+ curDom[1]
        fval = feval(g, x)
        vals_exact = opi[j].(x)
        err = fval - vals_exact
        result[j] = norm(err .- sum(err) / length(err), Inf) < 1e7 * eps() * norm(vals_exact, Inf)
    end
    @test all(result)

    ## piecewise smooth chebfun: SMOOTHFUN + SINGFUN.
    dom = [-1, 1]
    domCheck = [dom[1] + 0.1, dom[2] - 0.1]
    op = x -> sin(100 * x) / ((x - dom[1])^0.5 * msqrt(x - dom[2]))
    f = chebfun(op, dom, "exps", [-0.5, -0.5])
    warning_off("CHEBFUN:SINGFUN:plus:exponentDiff")
    g = cumsum(f)
    warning_on("CHEBFUN:SINGFUN:plus:exponentDiff")

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]
    gval = feval(g, x)
    # needs core: splitting
    @test_broken begin
        f_check = chebfun(op, domCheck, "splitting", "on")
        g_check = cumsum(f_check)
        vals_check = feval(g_check, x)
        err = gval - vals_check
        err = norm(err .- sum(err) / length(err), Inf)
        tol = 5e5 * eps() * norm(vals_check, Inf)
        err < 1e2 * tol
    end

    ## Tests for functions defined on unbounded domain:

    ## Function on [-inf inf]:
    dom = [-Inf, Inf]
    domCheck = [-1e2, 1e2]
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]
    op = x -> exp(-x^2)
    f = chebfun(op, dom)
    g = cumsum(f)
    gVals = feval(g, x)
    opg = x -> sqrt(pi) * erf(x) / 2 + sqrt(pi) / 2
    gExact = opg.(x)
    errg = norm(gVals - gExact, Inf)
    # needs core: get(::ChebFun, "vscale")
    @test_broken errg < 5e4 * eps() * get(g, "vscale")

    ## Function on [a inf]:
    dom = [1, Inf]
    domCheck = [1, 1e2]
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    # Blow-up function:
    op = x -> 5 * x
    f = chebfun(op, dom, "exps", [0, 1])
    g = cumsum(f)
    gVals = feval(g, x)
    # needs core: get(::ChebFun, "lval"), get(::ChebFun, "vscale")
    @test_broken begin
        opg = x -> 5 * x^2 / 2 - 5 / 2 + get(g, "lval")
        gExact = opg.(x)
        err = norm(gVals - gExact, Inf)
        tol = 200 * eps() * get(g, "vscale")
        err < tol
    end

    ## Piecewise function on [-inf b]:
    dom = [-Inf, -1, 3 * pi]
    domCheck = [-1e6, -1, 3 * pi]
    x1 = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]
    x2 = (domCheck[3] - domCheck[2]) .* rand(100) .+ domCheck[2]

    op1 = x -> exp(x)
    op2 = x -> sin(3 * x)
    f = chebfun(Any[op1, op2], dom)
    g = cumsum(f)
    g1Vals = feval(g, x1)
    g2Vals = feval(g, x2)
    opg1 = x -> exp(x)
    opg2 = x -> -cos(3 * x) / 3 + cos(-3) / 3 + exp(dom[2])
    err1 = g1Vals - opg1.(x1)
    err2 = g2Vals - opg2.(x2)
    # needs core: get(::ChebFun, "vscale")
    @test_broken norm([err1; err2], Inf) < 1e6 * eps() * get(g, "vscale")

    ## Check delta functions:
    x = chebfun(x -> x)
    # needs arith: heaviside
    @test_broken begin
        f = heaviside(x + 0.5) + heaviside(x) + heaviside(x - 0.5)
        fp = diff(f)
        fpp = diff(fp)
        fp = cumsum(fpp)
        norm(f - cumsum(fp)) < 100 * eps()
    end

    # Bug reported by LNT #1289:
    # needs arith: sign
    @test_broken begin
        f = sign(x) - x
        f2 = cumsum(diff(f))
        norm(f - f2) < 100 * eps()
    end

    # Check quasi matrix with delta functions:
    # needs arith: heaviside; core: horzcat, subsref S[:, k]
    @test_broken begin
        f = heaviside(x)
        g = heaviside(x - 0.5)
        s = [diff(f) diff(g)]
        S = cumsum(s)
        norm(S[:, 1] - f) < 100 * eps() && norm(S[:, 2] - g) < 100 * eps()
    end

    ## Check on trigfuns
    xr = pi .* xr
    # trigfun with zero mean
    f = chebfun(x -> cos(x + sqrt(3)) + sin(x - sqrt(2.1)), [-pi, pi], "trig", pref)
    If = cumsum(f)
    If_exact = x -> sin(x + sqrt(3)) - cos(x - sqrt(2.1)) - (sin(-pi + sqrt(3)) - cos(-pi - sqrt(2.1)))
    @test maximum(abs.(feval(If, xr) - If_exact.(xr))) < 10 * vscale(If) * eps()
    @test isPeriodicTech(If.funs[1])

    # trigfun without zero mean - should be converted to chebfun
    f = chebfun(x -> 1 + cos(x + sqrt(3)) + sin(x - sqrt(2.1)), [-pi, pi], "trig", pref)
    # needs core: chebfun(f::ChebFun) (conversion of a trig chebfun to chebtech)
    @test_broken begin
        If = cumsum(f)
        If_exact = x -> x + sin(x + sqrt(3)) - cos(x - sqrt(2.1)) -
                        (-pi + sin(-pi + sqrt(3)) - cos(-pi - sqrt(2.1)))
        maximum(abs.(feval(If, xr) - If_exact.(xr))) < 10 * vscale(If) * eps() &&
            !isPeriodicTech(If.funs[1])
    end

    # Array-valued trigfuns with zero-mean
    f3 = chebfun(x -> [cos(x), -sin(x), cos(x + sqrt(3))], [-pi, pi], "trig", pref)
    If3 = cumsum(f3)
    If3_exact = x -> [sin.(x) cos.(x) sin.(x .+ sqrt(3))] .- [sin(-pi) cos(-pi) sin(-pi + sqrt(3))]
    # needs struct: scalar vscale
    @test_broken maximum(abs.(feval(If3, xr) - If3_exact(xr))) < 10 * vscale(If3) * eps()
    @test isPeriodicTech(f3.funs[1])

    # Even length with non-zero mean
    f = chebfun(ones(32), [-pi, pi], "trig")
    # needs core: chebfun(f::ChebFun) (conversion of a trig chebfun to chebtech)
    @test_broken begin
        If = cumsum(f)
        If_exact = x -> x + pi
        maximum(abs.(feval(If, xr) - If_exact.(xr))) < 10 * vscale(If) * eps() &&
            !isPeriodicTech(If.funs[1])
    end

    # Even length with zero mean
    f = chebfun(sin.(trigpts(33, [-pi, pi])), [-pi, pi], "trig")
    If = cumsum(f)
    If_exact = x -> -cos(x) - 1
    @test maximum(abs.(feval(If, xr) - If_exact.(xr))) < 10 * vscale(If) * eps()
    @test isPeriodicTech(If.funs[1])

    ## See #1727
    x = chebfun(x -> x)
    n = 2
    # needs arith: power of chebfuns ((1+x).^b), times
    @test_broken begin
        a1 = 0
        b1 = 0.5
        w1 = (1 + x) .^ b1 .* (1 - x) .^ a1
        J1 = jacpoly(n, a1, b1)
        f1 = w1 .* J1
        F1 = cumsum(f1)
        a2 = eps()
        b2 = 0.5
        w2 = (1 + x) .^ b2 .* (1 - x) .^ a2
        J2 = jacpoly(n, a2, b2)
        f2 = w2 .* J2
        F2 = cumsum(f2)
        norm(F1 - F2, Inf) < 10 * eps()
    end
end
