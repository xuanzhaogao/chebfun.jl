# Port of tests/chebfun/test_mean.m
using Chebfun, Test, LinearAlgebra, Random, Statistics
using Chebfun: msqrt, mpower

# (Local NORMEST of the MATLAB test: max error at random points.)
function t_mean_normest(f, dom = nothing)
    seedRNG(6178)
    if dom === nothing
        x = 2 .* rand(100) .- 1
    else
        x = sum(dom) .* rand(10) .- dom[1]
    end
    return norm(feval(f, x), Inf)
end

@testset "chebfun/mean" begin
    pref = chebfunpref()

    ## Two arguments:
    f = chebfun(sin, pref)
    g = chebfun(cos, pref)
    h = chebfun(x -> 0.5 * (sin(x) + cos(x)), pref)
    @test t_mean_normest(mean(f, g) - h) < 10 * eps()

    @test begin
        f = chebfun(x -> [sin(x), cos(x)], pref)
        g = chebfun(x -> [cos(x), im * exp(x)], pref)
        h = 0.5 * (f + g)
        t_mean_normest(mean(f, g) - h) < 10 * eps()
    end

    ## One argument:
    f = chebfun(sin, pref)
    @test abs(mean(f)) < eps()
    # needs struct: transpose
    @test_broken abs(mean(transpose(f))) < eps()
    f = chebfun(x -> [sin(x), x], pref)
    @test norm(mean(f), Inf) < eps()
    # needs struct: transpose
    @test_broken norm(mean(transpose(f)), Inf) < eps()
    f = chebfun(x -> [sin(x), x], [0, 6], pref)
    # needs struct: scalar vscale
    @test_broken norm(mean(f) - sum(f) / 6, Inf) < vscale(f) * eps()
    # needs struct: transpose, scalar vscale
    @test_broken norm(mean(transpose(f)) - transpose(sum(f)) / 6, Inf) < vscale(f) * eps()

    ## singular function: a finite case
    dom = [-2, 7]
    # needs core: splitting
    @test_broken begin
        op = x -> sin(100 * x) / ((x - dom[1])^0.5 * msqrt(x - dom[2]))
        f = chebfun(op, dom, "exps", [-0.5, -0.5], "splitting", "on")
        m = mean(f)
        m_exact = -0.01273522016443600im
        abs(m - m_exact) < 1e5 * eps() * abs(m_exact)
    end

    ## singular function: an infinite case
    # needs core: splitting
    @test_broken begin
        op = x -> sin(100 * x) / ((x - dom[1])^1.5 * (dom[2] - x)^0.5)
        f = chebfun(op, dom, "exps", [-1.5, -0.5], "splitting", "on")
        m = mean(f)
        isinf(m)
    end

    ## singular function: a NaN case
    # needs core: splitting
    @test_broken begin
        op = x -> sin(98 * x) / ((x - dom[1])^1.5 * (dom[2] - x)^1.5)
        f = chebfun(op, dom, "exps", [-1.5, -1.5], "splitting", "on")
        m = mean(f)
        isnan(m)
    end

    ## Test for functions defined on unbounded domain:
    dom = [-Inf, 2, Inf]
    op1 = x -> x^2 * exp(-x^2)
    op2 = x -> (1 - exp(-x^2)) / x^2 + 2
    f = chebfun(Any[op1, op2], dom)
    M = mean(f)
    @test isnan(M)

    # Function defined on [0 Inf]:
    # needs core: splitting
    @test_broken begin
        dom = [0, Inf]
        # (MATLAB sin(Inf) = NaN; Julia throws a DomainError.)
        op = x -> 0.75 + (isfinite(x) ? sin(10 * x) : NaN) / exp(x)
        f = chebfun(op, dom, "splitting", "on")
        M = mean(f)
        abs(M - 0.75) < 1e2 * eps() * vscale(f)
    end

    x = chebfun(x -> x)
    # needs core: horzcat
    @test_broken begin
        f = mean([x 3 * x], 2)
        norm(f - 2 * x) < 1e2 * eps()
    end
    # needs core: horzcat
    @test_broken begin
        f = mean([x 3 * x], 1)
        norm(f - mean([x 3 * x])) == 0
    end
    # needs struct: transpose
    @test_broken norm(mean(x, 1) - mean(transpose(x), 2)) == 0
    # needs struct: adjoint
    @test_broken norm(mean(x') - 0) < 1e2 * eps()
    # needs struct: adjoint
    @test_broken norm(mean(x', 1) - x') == 0
end
