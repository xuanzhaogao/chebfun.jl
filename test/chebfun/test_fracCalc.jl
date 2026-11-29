# Port of tests/chebfun/test_fracCalc.m
using Chebfun, Test, LinearAlgebra, SpecialFunctions
using Chebfun: linspace, numel

@testset "chebfun/fracCalc" begin
    pref = chebfunpref()
    dom = [0, 1]

    # Test values:
    xx = collect(linspace(dom[1] + 0.1, dom[2] - 0.1, 10))

    ## Polynomials
    x = chebfun(x -> x, dom)
    q = sqrt(2) / 2
    for n in [1, 4]
        # needs arith: power; struct: quasimatrix
        @test_broken begin
            U = diff(x .^ n, q)
            tru = gamma(n + 1) / gamma(n + 1 - q) *
                  chebfun(x -> x^(n - q), dom, "exps", [n - q, 0])
            err = norm(tru(xx) - U(xx), Inf)
            err < 10 * eps() * vscale(U) * hscale(U)
        end
    end

    ## Exponential
    u = chebfun(x -> exp(x), dom)
    trueC = chebfun(x -> erf(sqrt(x)) * exp(x) + 1 / sqrt(pi * x), dom, "exps", [-0.5, 0])
    trueRL = chebfun(x -> erf(sqrt(x)) * exp(x), dom, "exps", [0.5, 0])
    # RL
    # needs struct: quasimatrix
    @test_broken begin
        U = diff(u, 0.5, "Caputo")
        err = norm(trueRL(xx) - U(xx), Inf)
        err < 10 * eps() * vscale(U) * hscale(U)
    end
    # Caputo
    # needs struct: quasimatrix
    @test_broken begin
        U = diff(u, 0.5, "RL")
        err = norm(trueC(xx) - U(xx), Inf)
        err < 1e2 * eps() * vscale(U) * hscale(U)
    end

    ## Integrate twice:
    xx = collect(linspace(-sqrt(2) * pi + 0.1, pi - 0.1, 10))
    f = chebfun(sin, [-sqrt(2) * pi, pi])
    @test begin
        F = cumsum(f)
        G = fracInt(fracInt(f, 0.3), 0.7)
        err = norm(feval(F, xx) - feval(G, xx), Inf)
        err < 10 * eps() * vscale(G) * hscale(G)
    end

    ## Differentiate twice:
    # needs struct: quasimatrix
    @test_broken begin
        F = diff(f)
        G = fracDiff(fracDiff(f, 0.3), 0.7)
        err = norm(feval(F, xx) - feval(G, xx), Inf)
        err < 1e2 * eps() * vscale(G) * hscale(G)
    end

    ## Test quasimatrix support
    # needs struct: cheb2quasi, quasimatrix; linalg: vander; core: subsref V[:, k]
    @test_broken begin
        x = chebfun(x -> x, [0, 1])
        V = cheb2quasi(vander(x, 5))
        F = diff(V, 0.5)
        err = 0.0
        for k in 1:numel(V)
            err = err + norm(diff(V[:, k], 0.5) - F[:, k])
        end
        err < 10 * eps()
    end
end
