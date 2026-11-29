# Port of tests/chebfun/test_sum.m
using Chebfun, Test, LinearAlgebra, Random
using Chebfun: numel

@testset "chebfun/sum" begin
    pref = chebfunpref()

    # Generate a few random points in [-1 1] to use as test values.
    seedRNG(7681)
    xr = 2 .* rand(1000) .- 1

    ## SCALAR-VALUED

    # Check the empty case.
    @test sum(chebfun()) == 0

    # Check operation in the general case.
    f = chebfun(Any[x -> exp(4 * pi * im * x), exp, exp], [-1, 0, 0.5, 1], pref)
    @test abs(sum(f) - (exp(1) - 1)) < 10 * vscale(f) * eps()

    # Check operation for row chebfuns.
    # needs struct: transpose
    @test_broken begin
        ft = transpose(f)
        abs(sum(ft) - (exp(1) - 1)) < 10 * vscale(ft) * eps()
    end

    # Check sum over a subdomain.
    @test abs(sum(f, [-1, 1]) - (exp(1) - 1)) < 10 * vscale(f) * eps()
    @test abs(sum(f, [-1, 0])) < 10 * vscale(f) * eps()
    @test abs(sum(f, [0, 1]) - (exp(1) - 1)) < 10 * vscale(f) * eps()

    # Check sum between chebfun limits.
    f = chebfun(exp, [-1, -0.5, 0, 0.5, 1], pref)
    a = chebfun(x -> x^2 - 1, [-1, 1])
    b = chebfun(x -> -x^2 + 1, [-1, 1])

    F1 = sum(f, a, 1)
    F1_exact = x -> exp(1) - exp(x^2 - 1)
    @test norm(feval(F1, xr) - F1_exact.(xr), Inf) < 10 * vscale(F1) * eps()

    F2 = sum(f, -1, b)
    F2_exact = x -> exp(-x^2 + 1) - exp(-1)
    @test norm(feval(F2, xr) - F2_exact.(xr), Inf) < 10 * vscale(F2) * eps()

    F3 = sum(f, a, b)
    F3_exact = x -> exp(-x^2 + 1) - exp(x^2 - 1)
    @test norm(feval(F3, xr) - F3_exact.(xr), Inf) < 10 * vscale(F3) * eps()

    ## ARRAY-VALUED
    f = chebfun(x -> [sin(x), cos(x), exp(x)], [-1, -0.5, 0, 0.5, 1])
    # needs struct: scalar vscale(f) of an array-valued chebfun
    @test_broken norm(sum(f) - [0 2*sin(1) (exp(1) - exp(-1))], Inf) < 10 * vscale(f) * eps()

    # needs struct: transpose
    @test_broken begin
        ft = transpose(f)
        norm(sum(ft) - [0, 2 * sin(1), (exp(1) - exp(-1))], Inf) < 10 * vscale(ft) * eps()
    end

    # needs struct: scalar vscale
    @test_broken norm(sum(f, [-1, 1]) - [0 2*sin(1) (exp(1) - exp(-1))], Inf) < 10 * vscale(f) * eps()

    # needs struct: scalar vscale
    @test_broken norm(sum(f, [-1, 0]) - [(cos(-1) - 1) sin(1) (1 - exp(-1))], Inf) <
                 10 * vscale(f) * eps()

    # needs struct: extractColumns; arith: compose(f::ChebFun, g::ChebFun)
    @test_broken begin
        F1 = sum(f, a, 1)
        F1_exact = x -> [cos(x^2 - 1) - cos(1), sin(1) - sin(x^2 - 1), exp(1) - exp(x^2 - 1)]
        err = feval(F1, xr) - permutedims(reduce(hcat, F1_exact.(xr)))
        norm(vec(err), Inf) < 10 * vscale(F1) * eps()
    end
    @test_broken begin
        F2 = sum(f, -1, b)
        F2_exact = x -> [cos(-1) - cos(-x^2 + 1), sin(-x^2 + 1) - sin(-1), exp(-x^2 + 1) - exp(-1)]
        err = feval(F2, xr) - permutedims(reduce(hcat, F2_exact.(xr)))
        norm(vec(err), Inf) < 10 * vscale(F2) * eps()
    end
    @test_broken begin
        F3 = sum(f, a, b)
        F3_exact = x -> [-cos(-x^2 + 1) + cos(x^2 - 1), sin(-x^2 + 1) - sin(x^2 - 1),
                         exp(-x^2 + 1) - exp(x^2 - 1)]
        err = feval(F3, xr) - permutedims(reduce(hcat, F3_exact.(xr)))
        norm(vec(err), Inf) < 1e2 * vscale(F3) * eps()
    end

    ## Check dim argument.
    g = sum(f, 2)
    g_exact = x -> sin(x) + cos(x) + exp(x)
    @test norm(feval(g, xr) - g_exact.(xr), Inf) < 10 * vscale(g) * eps()

    # needs struct: transpose
    @test_broken begin
        ft = transpose(f)
        g = sum(ft, 1)
        g_exact = x -> sin(x) + cos(x) + exp(x)
        norm(feval(g, xr) - permutedims(g_exact.(xr)), Inf) < 10 * vscale(g) * eps()
    end

    ## Check error conditions.
    err = try
        sum(f, -2, 2); nothing
    catch ME
        ME
    end
    @test err isa ChebfunError && err.identifier == "CHEBFUN:CHEBFUN:sum:sumSubDom:ab"

    # needs struct: extractColumns
    @test_broken begin
        err = try
            sum(f, -2, b); nothing
        catch ME
            ME
        end
        err isa ChebfunError && err.identifier == "CHEBFUN:CHEBFUN:sum:sumSubDom:a"
    end

    @test_broken begin
        err = try
            sum(f, a, 2); nothing
        catch ME
            ME
        end
        err isa ChebfunError && err.identifier == "CHEBFUN:CHEBFUN:sum:sumSubDom:b"
    end

    ## QUASIMATRICES:
    # needs struct: quasimatrix
    @test_broken begin
        f = quasimatrix(x -> [sin(x), cos(x), exp(x)], [-1, -0.5, 0, 0.5, 1])
        norm(sum(f) - [0 2*sin(1) (exp(1) - exp(-1))], Inf) < 10 * vscale(f) * eps()
    end
    @test_broken begin
        f = quasimatrix(x -> [sin(x), cos(x), exp(x)], [-1, -0.5, 0, 0.5, 1])
        ft = transpose(f)
        norm(sum(ft) - [0, 2 * sin(1), (exp(1) - exp(-1))], Inf) < 10 * vscale(ft) * eps()
    end
    @test_broken begin
        f = quasimatrix(x -> [sin(x), cos(x), exp(x)], [-1, -0.5, 0, 0.5, 1])
        norm(sum(f, [-1, 1]) - [0 2*sin(1) (exp(1) - exp(-1))], Inf) < 10 * vscale(f) * eps()
    end
    @test_broken begin
        f = quasimatrix(x -> [sin(x), cos(x), exp(x)], [-1, -0.5, 0, 0.5, 1])
        norm(sum(f, [-1, 0]) - [(cos(-1) - 1) sin(1) (1 - exp(-1))], Inf) < 10 * vscale(f) * eps()
    end

    ## Test on singular function: piecewise smooth chebfun - splitting on.
    dom = [-2, 7]
    pow = -0.5
    op = x -> (x - dom[1])^pow * sin(100 * x)
    # needs core: splitting
    @test_broken begin
        f = chebfun(op, dom, "exps", [pow, 0], "splitting", "on")
        I = sum(f)
        I_exact = 0.17330750941063138
        abs(I - I_exact) < 1e3 * eps() * abs(I_exact)
    end

    ## Test for functions defined on unbounded domain:

    # Functions on [-inf inf]:
    dom = [-Inf, 2, Inf]
    op1 = x -> x^2 * exp(-x^2)
    op2 = x -> (1 - exp(-x^2)) / x^2
    f = chebfun(Any[op1, op2], dom)
    I = sum(f)
    # The exact solution is obtained using Matlab symbolic toolbox:
    IExact = 1.364971769155161
    err = abs(I - IExact)
    # needs core: get(::ChebFun, "vscale")
    @test_broken err < 1e7 * eps() * get(f, "vscale")

    # Functions on [0 inf]:
    dom = [0, Inf]
    op1 = x -> x * exp(-x)
    f = chebfun(op1, dom)
    I1 = sum(f)
    IExact = 1
    err1 = abs(I1 - IExact)
    # needs core: get(::ChebFun, "vscale")
    @test_broken err1 < 2e5 * eps() * get(f, "vscale")

    x = chebfun(x -> x, dom)
    # needs arith: exp(f::ChebFun) on an unbounded domain (x .* exp(-x)); core: get
    @test_broken begin
        g = x .* exp(-x)
        warning_off("CHEBFUN:UNBNDFUN:sum:slowDecay")
        I2 = sum(g)
        warning_on("CHEBFUN:UNBNDFUN:sum:slowDecay")
        err2 = abs(I2 - IExact)
        tol = 2e10 * eps() * get(f, "vscale")
        err2 < tol
    end

    # Function on [-Inf Inf]:
    # (MATLAB cos(Inf) = NaN; Julia throws a DomainError.)
    f = chebfun(x -> exp(-x^2 / 16) * (1 + 0.2 * (isfinite(x) ? cos(10 * x) : NaN)), [-Inf, Inf])
    # Suppress expected warnings which may occur on certain machines:
    warning_off("CHEBFUN:UNBNDFUN:sum:slowDecay")
    I = sum(f)
    warning_on("CHEBFUN:UNBNDFUN:sum:slowDecay")
    IExact = 7.0898154036220641
    err = abs(I - IExact)
    # needs core: get(::ChebFun, "vscale")
    @test_broken err < 1e9 * eps() * get(f, "vscale")

    # #496
    k = 3
    op = t -> exp(-t) / (1 + k * t)
    f = chebfun(op, [0, Inf])
    I = sum(f)
    # The following exact result is obtained using Matlab symbolic toolbox:
    I_exact = 0.385602012136694
    err = abs(I - I_exact)
    # needs core: get(::ChebFun, "vscale")
    @test_broken err < 2e1 * eps() * get(f, "vscale")

    # #920: sum of array-valued chebfun defined on unbounded domain:
    # (same function which decays fast enough to be integrable):
    f = chebfun(x -> exp.(-[x, x] .^ 2), [0, Inf])
    I = sum(f)
    # The following exact value is obtained by Mathematica.
    I_exact = 0.886226925452758 * ones(1, 2)
    # needs core: get(::ChebFun, "vscale")
    @test_broken norm(I - I_exact, Inf) < 1e1 * eps() * get(f, "vscale")

    # #920: (different functions but both decay fast so that integrable)
    f = chebfun(x -> [exp(-x^2), 1 / (x^3)], [1, Inf])
    I = sum(f)
    I_exact = [0.139402792640331 0.5]
    # needs core: get(::ChebFun, "vscale")
    @test_broken norm(I - I_exact, Inf) < 1e6 * eps() * get(f, "vscale")

    # #920: (two different functions one of which is integrable and the
    # other one is not):
    f = chebfun(x -> [exp(-x^2), 0 * x + 1], [1, Inf])
    I = sum(f)
    I_exact = 0.139402792640331
    # needs core: get(::ChebFun, "vscale")
    @test_broken abs(I[1] - I_exact) < 1e1 * eps() * get(f, "vscale") && isinf(I[2])

    ## Complex limits are not supported
    f = chebfun(sin)
    @test_throws ChebfunError sum(f, [0, im])

    # Invalid subdomains in reverse order
    t = chebfun(t -> t, [0, 1])
    @test_throws ChebfunError sum(t, 0, -1)
end
