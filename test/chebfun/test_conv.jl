# Port of tests/chebfun/test_conv.m
using Chebfun, Test, LinearAlgebra

@testset "chebfun/conv" begin
    pref = chebfunpref()

    # Construct a few CHEBFUN objects for the tests.
    f = chebfun(x -> x, [-1, 1])
    g = chebfun(x -> sin(5 * x), [2, 4])
    h = chebfun(x -> cos(2 * x), [-3, 1])
    p = chebfun(x -> sin(15 * x), [-1, 1])
    q = chebfun(x -> exp(cos(3 * x)), [-1, 1])

    ## 1. Test the commutativity.
    # needs struct: issing; core: tweakDomain, restrict, defineInterval, simplify
    @test_broken begin
        H1 = conv(f, g)
        H2 = conv(g, f)
        norm(H1 - H2) < 100 * eps()
    end

    ## 2. Test the associativity.
    # needs struct: issing; core: tweakDomain, restrict, defineInterval, simplify
    @test_broken begin
        H1 = conv(conv(f, g), h)
        H2 = conv(f, conv(g, h))
        norm(H1 - H2) < 100 * eps()
    end

    ## 3. Test the distributivity.
    # needs struct: issing; core: tweakDomain, restrict, defineInterval, simplify
    @test_broken begin
        H1 = conv(f, (p + q))
        H2 = conv(f, p) + conv(f, q)
        norm(H1 - H2) < 100 * eps()
    end

    ## 4. Test B-splines.
    # needs struct: issing; core: tweakDomain, restrict, defineInterval, simplify
    @test_broken begin
        B = (1 / 6) * chebfun(Any[x -> (2 + x)^3,
                                  x -> 1 + 3 * (1 + x) + 3 * (1 + x)^2 - 3 * (1 + x)^3,
                                  x -> 1 + 3 * (1 - x) + 3 * (1 - x)^2 - 3 * (1 - x)^3,
                                  x -> (2 - x)^3], collect(-2.0:2.0))
        s = chebfun(1, [-0.5, 0.5])
        f = s
        for k in 1:3
            f = conv(f, s)
        end
        norm(f - B) < 100 * eps() * vscale(f)
    end

    ## 5. Test more splines.
    # needs struct: issing; core: tweakDomain, restrict, defineInterval, simplify
    @test_broken begin
        f = chebfun(1 / 2)
        g = f
        for j in 2:4
            g = conv(f, g)
        end
        abs(feval(g, 1) - 23 / 96) < 100 * eps()
    end

    ## 6. Test the example from the HELP text:
    # needs struct: issing; core: tweakDomain, restrict, defineInterval, simplify
    @test_broken begin
        f = chebfun(1 / 2)
        g = f
        for j in 2:4
            g = conv(f, g)
        end
        g1 = g(0.1)
        for j in 1:4
            g = diff(g)
        end
        g2 = g(0.1)
        err = abs(g1 - 0.332114583333333) + abs(g2 - 0)
        err < 1e-14
    end

    ## 7. Test the example from ATAP
    # needs core: chebfun option "chebkind"; struct: issing; core: tweakDomain, restrict, defineInterval, simplify
    @test_broken begin
        a = 0.2885554757
        b = 0.3549060246
        g = chebfun(x -> sin(1 / x) * sin(1 / sin(1 / x)), [a, b], 80, "chebkind", 2)
        t = 1e-7
        f = chebfun(x -> exp(-x^2 / (4 * t)) / sqrt(4 * pi * t), 0.003 .* [-1, 1])
        h = conv(f, g)
        err = abs(norm(h, 2) - 0.029781437647379)
        tol = 10 * max(get(f, "vscale") * eps(), eps() * get(g, "vscale"))
        err < tol
    end

    ## An Example due to Mohsin Javed:
    f = chebfun(x -> x, [-1.5, 0])
    g = chebfun(x -> sin(x), [-1, 1])
    # needs struct: issing; core: tweakDomain, restrict, defineInterval, simplify
    @test_broken begin
        h1 = conv(f, g)
        h2 = conv(f, g, "old")
        tol = 10 * max(get(f, "vscale") * eps(), eps() * get(g, "vscale"))
        norm(h1 - h2, Inf) < tol
    end
    tol = 10 * max(Chebfun.vscale(f) * eps(), eps() * Chebfun.vscale(g))

    ## Testing Delta function convolution
    # Delta function reproduces the function under convolution:
    # needs struct: dirac; struct: issing; core: tweakDomain, restrict, defineInterval, simplify
    @test_broken begin
        f = chebfun(Any[x -> sin(x), x -> cos(x), x -> sin(4 * x^2)], [-2, -1, 0, 1])
        x = chebfun(x -> x, [-2, 1])
        d = dirac(x)
        g = conv(d, f)
        g = restrict(g, [-2, 1])
        pv = copy(g.pointValues)
        pv[1] = 2 * pv[1]
        pv[end] = 2 * pv[end]
        g.pointValues = pv
        norm(f - g, Inf) < tol
    end

    # Derivative of delta function differentiates the function:
    x = chebfun(x -> x)
    # needs struct: dirac; struct: issing; core: tweakDomain, restrict, defineInterval, simplify
    @test_broken begin
        f = sin(x)
        g = conv(f, diff(dirac(x)))
        g = restrict(g, [-1, 1])
        pv = copy(g.pointValues)
        pv[1] = 2 * pv[1]
        pv[end] = 2 * pv[end]
        g.pointValues = pv
        norm(g - cos(x), Inf) < 10 * tol
    end

    # Second order ODE via delta functions and convolutions:
    # g = f'' + f
    # needs struct: dirac; struct: issing; core: tweakDomain, restrict, defineInterval, simplify
    @test_broken begin
        f = sin(x)
        g = conv(f, diff(dirac(x), 2) + dirac(x))
        g = restrict(g, [-1, 1])
        pv = copy(g.pointValues)
        pv[1] = 2 * pv[1]
        pv[end] = 2 * pv[end]
        g.pointValues = pv
        norm(g, Inf) < 1e3 * tol
    end

    ## Maurice's Cox examples:
    fX1 = chebfun(x -> exp(x), [0, log(2)])
    fX2 = chebfun(x -> exp(x), [log(2), log(3)])
    fX3 = chebfun(x -> exp(x), [log(3), log(4)])
    # needs struct: issing; core: tweakDomain, restrict, defineInterval, simplify
    @test_broken begin
        g1 = conv(fX1, fX3)
        g2 = conv(g1, fX2)
        g3 = conv(fX1, fX2)
        g4 = conv(g3, fX3)
        normest(g2 - g4) < 1e1 * tol
    end
    # needs struct: issing; core: tweakDomain, restrict, defineInterval, simplify
    @test_broken begin
        g1 = conv(fX1, fX3)
        g2 = conv(g1, fX2)
        g5 = conv(fX2, fX3)
        g6 = conv(g5, fX1)
        normest(g2 - g6) < 1e1 * tol
    end

    ## test 'same' option
    f = chebfun(x -> exp(-x^2), [-10, 10])
    g = chebfun(x -> exp(-x^2), [-20, 20])
    # needs struct: issing; core: tweakDomain, restrict, defineInterval, simplify
    @test_broken begin
        h = conv(f, f, "same")
        norm(h.domain[[1, end]] - [-10, 10], Inf) < eps() * 10
    end
    # needs struct: issing; core: tweakDomain, restrict, defineInterval, simplify
    @test_broken begin
        h = conv(f, g, "same")
        norm(h.domain[[1, end]] - [-10, 10], Inf) < eps() * 10
    end

    ## test quasimatrix option
    f = chebfun(sin)
    g = chebfun(cos)
    # needs core: horzcat; struct: mat2cell; struct: issing; core: tweakDomain, restrict, defineInterval, simplify
    @test_broken begin
        fg = [f g]
        gg = [g g]
        h1 = conv(fg, gg)
        h2 = [conv(f, g) conv(g, g)]
        norm(h1 - h2) < eps() * 10
    end
    # needs core: horzcat; struct: mat2cell; struct: issing; core: tweakDomain, restrict, defineInterval, simplify
    @test_broken begin
        ffg = conv([f f], g)
        fgg = conv(f, [g g])
        norm(ffg - fgg) < 10 * eps()
    end
    # needs arith: abs; struct: issing; core: tweakDomain, restrict, defineInterval, simplify
    @test_broken begin
        x = chebfun(x -> x)
        phi = t -> chebfun(x -> exp(-x^2 / (4 * t)) / sqrt(4 * pi * t))
        f = 1 - 0.2 * x - abs(x - 0.2)
        fsmooth = conv(f, phi(1e-4), "same")
        norm(f - fsmooth) < 0.01
    end

    ## test small intervals
    # needs classicfun: bndfun conv quadrature branch (legpts needs nargout=2); struct: issing; core: tweakDomain, restrict, defineInterval, simplify
    @test_broken begin
        f = chebfun(sin)
        g = chebfun(cos, [-1, 1] ./ 1e3)
        h1 = conv(f, g)
        h2 = conv(f, g, "Old")
        norm(h1 - h2) < eps() * 10
    end
    # needs classicfun: bndfun conv quadrature branch (legpts needs nargout=2); struct: issing; core: tweakDomain, restrict, defineInterval, simplify
    @test_broken begin
        f = chebfun(sin)
        g = chebfun(cos, [-1, 1] ./ 1e6)
        h1 = conv(f, g)
        h2 = conv(f, g, "Old")
        norm(h1 - h2) < eps() * 10
    end

    ## Issue #2456
    # This would crash because it would result in an interval of (relative)
    # width less than eps.
    # needs classicfun: bndfun conv quadrature branch (legpts needs nargout=2); arith: sign; struct: issing; core: tweakDomain, restrict, defineInterval, simplify
    @test_broken begin
        z = chebfun(z -> z, [-0.1, 0, 0.1])
        g = sign(z)
        f16 = chebfun(Any[0, chebpoly(16), 0], [-1.1, -1, 1, 1.1])
        f17 = chebfun(Any[0, chebpoly(17), 0], [-1.1, -1, 1, 1.1])
        convolution16 = conv(f16, g)
        convolution17 = conv(f17, g)
        true
    end
end
