# Port of tests/diskfun/test_composition_operators.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "diskfun/composition_operators" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb2Prefs.chebfun2eps
    f = diskfun((x, y) -> cos(x * y) + sin(x * (y)))
    # Multiplication
    x = diskfun((x, y) -> x)
    y = diskfun((x, y) -> y)
    exact = (x, y) -> (cos(x * y) + sin(x * y)) * sin((x - 0.1) * (y + 0.4))
    g = diskfun((x, y) -> exact(x, y))
    @test norm(g - f .* sin.((x - 0.1) .* (y + 0.4))) < tol
    # Cosine
    exact = (x, y) -> cos(cos(x * y) + sin(x * y))
    g = diskfun((x, y) -> exact(x, y))
    @test norm(g - cos(f)) < tol
    # Cosh
    exact = (x, y) -> cosh(cos(x * y) + sin(x * y))
    g = diskfun((x, y) -> exact(x, y))
    @test norm(g - cosh(f)) < tol
    # Sine
    exact = (x, y) -> sin(cos(x * y) + sin(x * y))
    g = diskfun((x, y) -> exact(x, y))
    @test norm(g - sin(f)) < tol
    # Sinh
    exact = (x, y) -> sinh(cos(x * y) + sin(x * y))
    g = diskfun((x, y) -> exact(x, y))
    @test norm(g - sinh(f)) < tol
    # Multiple operations:
    f = diskfun((x, y) -> sin(pi * x * y))
    @test norm(f + f + f - 3 * f) < 100 * tol
    @test norm(f .* f - f .^ 2) < tol
    # Composition with a CHEBFUN with one column:
    f = diskfun((x, y) -> x + y)
    g = chebfun(t -> t^2, [-2, 2])
    h = compose(f, g)
    h_true = diskfun((x, y) -> (x + y)^2)
    @test norm(h - h_true) < tol
    # ... and a CHEBFUN with two columns:
    G = chebfun(t -> [t^2, exp(t)], [-2, 2])
    H = compose(f, G)
    H_true = diskfunv((x, y) -> (x + y)^2, (x, y) -> exp(x + y))
    @test norm(H - H_true) < tol
    # Composition with a CHEBFUN2 and a CHEBFUN2V:
    f = diskfun((x, y) -> x + y)
    g = chebfun2((x, y) -> x^2 + y^2, [-2, 2, -2, 2])
    h = compose(f, g)
    h_true = diskfun((x, y) -> (x + y)^2)
    @test norm(h - h_true) < tol
    H = compose(f, [g; g])
    H_true = [h_true; h_true]
    @test norm(H - H_true) < tol
end
