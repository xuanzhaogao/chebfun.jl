# Port of tests/spherefun/test_composition_operators.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
using ChebfunCore: mcosh, msinh
@testset "spherefun/composition_operators" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb2Prefs.chebfun2eps

    f = spherefun((x, y, z) -> cos(x * y) + sin(x * y) + z - 0.1)
    x = spherefun((x, y, z) -> x)
    y = spherefun((x, y, z) -> y)
    z = spherefun((x, y, z) -> z)

    # Times:
    exact = (x, y, z) -> (cos(x * y) + sin(x * y) + z - 0.1) * sin(z * (x - 0.1) * (y + 0.4))
    g = spherefun((x, y, z) -> exact(x, y, z))
    @test norm(g - f .* sin(z .* (x - 0.1) .* (y + 0.4))) < 100 * tol

    # Cos:
    exact = (x, y, z) -> cos(cos(x * y) + sin(x * y) + z - 0.1)
    g = spherefun((x, y, z) -> exact(x, y, z))
    @test norm(g - cos(f)) < tol

    # Cosh:
    exact = (x, y, z) -> mcosh(cos(x * y) + sin(x * y) + z - 0.1)
    g = spherefun((x, y, z) -> exact(x, y, z))
    @test norm(g - cosh(f)) < tol

    # Sin:
    exact = (x, y, z) -> sin(cos(x * y) + sin(x * y) + z - 0.1)
    g = spherefun((x, y, z) -> exact(x, y, z))
    @test norm(g - sin(f)) < tol

    # Sinh:
    exact = (x, y, z) -> msinh(cos(x * y) + sin(x * y) + z - 0.1)
    g = spherefun((x, y, z) -> exact(x, y, z))
    @test norm(g - sinh(f)) < tol

    # Plus and times:
    f = spherefun((x, y, z) -> z + sin(pi * x * y))
    @test norm(f + f + f - 3 * f) < 100 * tol
    @test norm(f .* f - f .^ 2) < tol

    # Compose with a CHEBFUN:
    f = spherefun((x, y, z) -> z + sin(pi * x * y))
    g = chebfun(t -> t^2, [-1.5, 1.5])
    h_true = spherefun((x, y, z) -> (z + sin(pi * x * y))^2)
    h = compose(f, g)
    @test norm(h - h_true) < tol

    # Compose with a CHEBFUN with three columns:
    f = spherefun((x, y, z) -> z + sin(pi * x * y))
    G = chebfun(t -> [t^2, t, -t^2], [-1.5, 1.5])
    H_true = spherefunv((x, y, z) -> (z + sin(pi * x * y))^2,
                        (x, y, z) -> z + sin(pi * x * y), (x, y, z) -> -(z + sin(pi * x * y))^2)
    H = compose(f, G)
    @test norm(H - H_true) < tol

    # Compose with a CHEBFUN2:
    f = spherefun((x, y, z) -> z + sin(pi * x * y))
    g = chebfun2((x, y) -> x + y, [-2, 2, -2, 2])
    h_true = f
    h = compose(f, g)
    @test norm(h - h_true) < tol

    # Compose with a CHEBFUN2V:
    G = [g; g; g]
    H_true = [f; f; f]
    H = compose(f, G)
    @test norm(H - H_true) < tol
end
