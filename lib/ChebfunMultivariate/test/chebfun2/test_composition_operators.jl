using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_composition_operators.m
@testset "chebfun2/composition_operators" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps
    f = chebfun2((x, y) -> cos(x * y) + sin(x * y) + y - 0.1)
    # Multiplication
    x = chebfun2((x, y) -> x)
    y = chebfun2((x, y) -> y)
    exact = (x, y) -> (cos(x * y) + sin(x * y) + y - 0.1) * sin((x - 0.1) * (y + 0.4))
    g = chebfun2((x, y) -> exact(x, y))
    @test norm(g - f .* sin((x - 0.1) .* (y + 0.4))) < tol
    # Cosine
    exact = (x, y) -> cos(cos(x * y) + sin(x * y) + y - 0.1)
    g = chebfun2((x, y) -> exact(x, y))
    @test norm(g - cos(f)) < tol
    # Cosh
    exact = (x, y) -> cosh(cos(x * y) + sin(x * y) + y - 0.1)
    g = chebfun2((x, y) -> exact(x, y))
    @test norm(g - cosh(f)) < tol
    # Sine
    exact = (x, y) -> sin(cos(x * y) + sin(x * y) + y - 0.1)
    g = chebfun2((x, y) -> exact(x, y))
    @test norm(g - sin(f)) < tol
    # Sinh
    exact = (x, y) -> sinh(cos(x * y) + sin(x * y) + y - 0.1)
    g = chebfun2((x, y) -> exact(x, y))
    @test norm(g - sinh(f)) < tol
    # Multiple operations:
    f = chebfun2((x, y) -> sin(10 * x * y), [-1, 2, -1, 1])
    @test norm(f + f + f - 3 * f) < 100 * tol
    @test norm(f .* f - f .^ 2) < tol
    # Compose a CHEBFUN2 f with a CHEBFUN g (one column):
    f = chebfun2((x, y) -> x + y)
    g = chebfun(t -> t^2, [-2, 2])
    h = compose(f, g)
    h_true = chebfun2((x, y) -> (x + y)^2)
    @test norm(h - h_true) < tol
    @test !isPeriodicTech(h)
    # Compose a CHEBFUN2 f with a CHEBFUN G (two columns):
    f = chebfun2((x, y) -> x + y)
    G = chebfun(t -> [t, t^2], [-2, 2])
    H = compose(f, G)
    H_true = chebfun2v((x, y) -> x + y, (x, y) -> (x + y)^2)
    @test norm(H - H_true) < tol
    # Compose a periodic CHEBFUN2 with a CHEBFUN g:
    f = chebfun2((x, y) -> cos(pi * x) * sin(y), [-1, 1, -pi, pi], "trig")
    g = chebfun(t -> t^2)
    h = compose(f, g)
    @test isPeriodicTech(h)
    @test norm(h.domain - f.domain) < tol
    g = chebfun(t -> [t, cos(t)])
    h = compose(f, g)
    @test isPeriodicTech(h)
    # Compose a complex-valued CHEBFUN2 f with a CHEBFUN2 g:
    f = chebfun2((x, y) -> x + im * y)
    g = chebfun2((x, y) -> x^2 + y^2)
    h_true = chebfun2((x, y) -> x^2 + y^2)
    h = compose(f, g)
    @test norm(h - h_true) < tol
    # Compose a periodic complex CHEBFUN2 f with a CHEBFUN2 g:
    f = chebfun2((x, y) -> exp(im * pi * x), "trig")
    g = chebfun2((x, y) -> x)
    h = compose(f, g)
    @test isPeriodicTech(h)
    G = chebfun2v((x, y) -> x, (x, y) -> y)
    H = compose(f, G)
    @test isPeriodicTech(H)
end
