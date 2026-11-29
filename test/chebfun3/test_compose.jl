# Port of tests/chebfun3/test_compose.m
using Chebfun, Test, LinearAlgebra

@testset "chebfun3/compose" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb3Prefs.chebfun3eps

    f = chebfun3((x, y, z) -> cos(x * y * z) + sin(x * y * z) + y - 0.1)

    ## Multiplication
    exact = (x, y, z) -> (cos(x * y * z) + sin(x * y * z) + y - 0.1) *
                         sin((x - 0.1) * (y + 0.4) * (z + 0.8))
    g = chebfun3((x, y, z) -> exact(x, y, z))
    # [x, y, z] = cheb.xyz:
    x = chebfun3((x, y, z) -> x); y = chebfun3((x, y, z) -> y); z = chebfun3((x, y, z) -> z)
    @test norm(g - f .* sin((x - 0.1) .* (y + 0.4) .* (z + 0.8))) < tol

    # Sine, Cosine, Sinh, Cosh, Tanh (of -f), Exp.  Also construction from a
    # CHEBFUN3 object (MATLAB's vectorised handle @(x,y,z) g(x,y,z)) with
    # each choice of 'fiberDim'.
    for (fn, sgn) in ((sin, 1), (cos, 1), (sinh, 1), (cosh, 1), (tanh, -1), (exp, 1))
        exact = (x, y, z) -> fn(sgn * (cos(x * y * z) + sin(x * y * z) + y - 0.1))
        g = chebfun3((x, y, z) -> exact(x, y, z))
        fs = sgn == 1 ? f : -f
        @test norm(g - fn(fs)) < tol
        gv = VecOp((x, y, z) -> g(x, y, z))
        g1 = chebfun3(gv, "fiberDim", 1)
        @test norm(g1 - fn(fs)) < tol
        g2 = chebfun3(gv, "fiberDim", 2)
        @test norm(g2 - fn(fs)) < tol
        g3 = chebfun3(gv, "fiberDim", 3)
        @test norm(g3 - fn(fs)) < tol
    end

    ## Multiple operations:
    f = chebfun3((x, y, z) -> sin(10 * x * y * z), [-1, 2, -1, 1, -3, -1])
    @test norm(f + f + f - 3 * f) < 100 * tol
    @test norm(f .* f - f .^ 2) < tol

    ## Compose a CHEBFUN3 f with a CHEBFUN g (one column):
    f = chebfun3((x, y, z) -> x)
    g = chebfun(t -> t^2)
    h = compose(f, g)
    @test norm(h - f .^ 2) < tol

    ## Compose a CHEBFUN3 f with a CHEBFUN g (two columns):
    f = chebfun3((x, y, z) -> x)
    g = chebfun(t -> [t, t^2])
    h = compose(f, g)
    @test norm(h - [f; f .^ 2]) < tol

    ## Compose a complex-valued CHEBFUN3 f with a CHEBFUN2 g:
    # needs chebfun2: chebfun2 constructor and feval
    @test_broken begin
        f = chebfun3((x, y, z) -> x + y + 1im * z)
        g = chebfun2((x, y) -> x^2 + y^2, [-2, 2, -1, 1])
        h_true = chebfun3((x, y, z) -> (x + y)^2 + z^2)
        h = compose(f, g)
        norm(h - h_true) < tol && !isPeriodicTech(h)
    end

    ## Compose a periodic CHEBFUN3 f with a CHEBFUN g
    f = chebfun3((x, y, z) -> cos(pi * x), "trig")
    g = chebfun(t -> t^2, [-1, 1])
    h = compose(f, g)
    @test isPeriodicTech(h)
    G = chebfun(t -> [t^2, cos(t)], [-1, 1])
    H = compose(f, G)
    @test isPeriodicTech(H)

    ## Compose a periodic complex CHEBFUN3 f with a CHEBFUN2 or CHEBFUN2V g:
    # needs chebfun2: chebfun2 / chebfun2v constructors and feval
    @test_broken begin
        f = chebfun3((x, y, z) -> exp(1im * pi * x), "trig")
        g = chebfun2((x, y) -> x + y, [-2, 2, -2, 2])
        h = compose(f, g)
        G = chebfun2v((x, y) -> x, (x, y) -> y, [-2, 2, -2, 2])
        H = compose(f, G)
        isPeriodicTech(h) && isPeriodicTech(H)
    end
end
