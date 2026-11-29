# Port of tests/chebfun/test_innerProduct.m
using Chebfun, Test, LinearAlgebra
using Chebfun: msqrt, mpower

@testset "chebfun/innerProduct" begin
    pref = chebfunpref()

    # Set a domain
    dom = [-2, 7]

    ## Test for singular function: piecewise smooth chebfun - splitting on.
    # needs core: splitting
    @test_broken begin
        pow1 = -0.3
        pow2 = -0.5
        op1 = x -> mpower(x - dom[2], pow1) * sin(100 * x)
        op2 = x -> mpower(x - dom[2], pow2) * cos(300 * x)
        f = chebfun(op1, dom, "exps", [0, pow1], "splitting", "on")
        g = chebfun(op2, dom, "exps", [0, pow2], "splitting", "on")
        I = innerProduct(f, g)
        I_exact = 0.35838148154346034 - 0.26037938759089226im
        abs(I - I_exact) < 1e5 * eps() * abs(I_exact)
    end

    ## Test for functions defined on unbounded domains:

    ## Functions on [-inf inf]:
    dom = [-Inf, Inf]
    # needs struct: cheb2quasi; core: get
    @test_broken begin
        opf = x -> 2 - exp(-x^2)
        opg = x -> exp(-x^2)
        f = chebfun(opf, dom)
        g = chebfun(opg, dom)
        I = innerProduct(f, g)
        IExact = (sqrt(pi) * (4 - sqrt(2))) / 2
        err = abs(I - IExact)
        err < 2e7 * max(eps() * get(f, "vscale"), eps() * get(g, "vscale"))
    end

    ## Functions on [a inf]:
    dom = [1, Inf]
    # needs struct: cheb2quasi; core: get
    @test_broken begin
        opf = x -> x
        opg = x -> exp(-x)
        f = chebfun(opf, dom, "exps", [0, 1])
        g = chebfun(opg, dom)
        warning_off("CHEBFUN:UNBNDFUN:sum:slowDecay")
        I = innerProduct(f, g)
        warning_on("CHEBFUN:UNBNDFUN:sum:slowDecay")
        IExact = 2 * exp(-1)
        err = abs(I - IExact)
        err < 1e9 * max(eps() * get(f, "vscale"), eps() * get(g, "vscale"))
    end

    ## Functions on [-inf b]:
    dom = [-Inf, -3 * pi]
    # needs struct: cheb2quasi; core: get
    @test_broken begin
        opf = x -> 1 / x
        opg = x -> 2 / x
        f = chebfun(opf, dom)
        g = chebfun(opg, dom)
        I = innerProduct(f, g)
        IExact = 2 / (3 * pi)
        err = abs(I - IExact)
        err < 1e5 * eps() * get(f, "vscale")
    end

    ## From #559
    x = chebfun(x -> x, [-1, 1], pref)
    # needs arith: abs, sqrt; core: horzcat, get
    @test_broken begin
        X = [x x]
        S = sqrt(abs(x))
        I = innerProduct(X, S)
        err = norm(I, Inf)
        tol = eps() * get(x, "vscale")
        err < tol
    end
    # needs arith: abs, sqrt, exp; core: horzcat, get
    @test_broken begin
        X = [x x]
        S = sqrt(abs(x))
        E = exp(X)
        I = innerProduct(E, S)
        err = norm(I .- 1.634574774192848, Inf)
        tol = maximum(eps() * get(E, "vscale"))
        err < tol
    end

    # Test inner products between chebfuns based on mixed techs.  (See #1784.)
    # needs core: chebfun(f::ChebFun, dom, "tech", T), get
    @test_broken begin
        f = chebfun(x -> sin(pi * x))
        g = chebfun(x -> sin(pi * x), "trig")
        err = abs(innerProduct(f, g) - 1)
        tol = 10 * eps() * get(f, "vscale")
        err < tol
    end

    f = chebfun(x -> [sin(pi * x), cos(pi * x)])
    g = chebfun(x -> [sin(pi * x), cos(pi * x)], "trig")
    # needs core: chebfun(f::ChebFun, dom, "tech", T), get
    @test_broken begin
        err = opnorm(innerProduct(f, g) - [1 0; 0 1], Inf)
        tol = 10 * eps() * get(f, "vscale")
        err < tol
    end

    # needs struct: cheb2quasi; core: domain(::Quasimatrix), get
    @test_broken begin
        fq = cheb2quasi(f)
        gq = cheb2quasi(g)
        err = opnorm(innerProduct(fq, gq) - [1 0; 0 1], Inf)
        tol = 10 * eps() * get(fq, "vscale")
        err < tol
    end
end
