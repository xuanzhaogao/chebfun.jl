# Port of tests/spherefun/test_subsref.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
using ChebfunCore: mexp
@testset "spherefun/subsref" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps

    # Evaluation in Cartesian coordinates:
    ff = (x, y, z) -> z * sin(x * (y - 0.1))
    f = spherefun(ff)
    x = 1 / sqrt(3)
    y = 1 / sqrt(3)
    z = -1 / sqrt(3)
    @test abs(f(x, y, z) - ff(x, y, z)) < tol

    # Evaluation in spherical coordinates:
    ff = (lam, th) -> mexp(cos(lam) * sin(th) * cos(th))
    f = spherefun(ff)
    lam = pi / 3
    th = pi / 4
    @test abs(f(lam, th) - ff(lam, th)) < tol

    # Latitude slices:
    ff = (lam, th) -> mexp(cos(lam) * sin(th) * cos(th))
    f = spherefun(ff)
    th1 = 0.2
    slice1 = chebfun(lam -> ff(lam, th1), [-pi, pi], "trig")
    th2 = 0.7
    slice2 = chebfun(lam -> ff(lam, th2), [-pi, pi], "trig")
    @test norm(transpose(f(:, [th1, th2])) - [slice1 slice2]) < tol

    # Longitude slices:
    ff = (lam, th) -> mexp(cos(lam) * sin(th) * cos(th))
    f = spherefun(ff)
    lam1 = 0.2
    slice1 = chebfun(th -> ff(lam1, th), [-pi, pi], "trig")
    lam2 = 0.7
    slice2 = chebfun(th -> ff(lam2, th), [-pi, pi], "trig")
    @test norm(f([th1, th2], :) - [slice1 slice2]) < tol

    # Slices in Cartesian coordinates:
    ff = (x, y, z) -> z * sin(x * (y - 0.1))
    f = spherefun(ff)
    z = 0.1
    th = acos(z)
    slice = chebfun(lam -> ff(cos(lam) * sin(th), sin(lam) * sin(th), z), [-pi, pi], "trig")
    @test norm(f(:, :, z) - slice) < tol

    ff = (x, y, z) -> z * sin(x * (y - 0.1))
    f = spherefun(ff)
    x = 0.1
    slice = chebfun(t -> ff(x, sqrt(1 - x^2) * cos(t), sqrt(1 - x^2) * sin(t)), [-pi, pi], "trig")
    @test norm(f(x, :, :) - slice) < tol

    ff = (x, y, z) -> z * sin(x * (y - 0.1))
    f = spherefun(ff)
    y = -0.4
    slice = chebfun(t -> ff(sqrt(1 - y^2) * cos(t), y, sqrt(1 - y^2) * sin(t)), [-pi, pi], "trig")
    @test norm(f(:, y, :) - slice) < tol

    # Properties:
    f = spherefun((lam, th) -> cos(lam) * sin(th))
    @test norm(f.rows - chebfun(lam -> cos(lam), [-pi, pi], "trig")) < tol ||
          norm(f.rows + chebfun(lam -> cos(lam), [-pi, pi], "trig")) < tol
    @test norm(f.cols - chebfun(th -> sin(th), [-pi, pi], "trig")) < tol ||
          norm(f.cols + chebfun(th -> sin(th), [-pi, pi], "trig")) < tol
    @test norm(f.domain - [-pi, pi, 0, pi]) < tol

    # Composition with a CHEBFUN:
    f = spherefun((x, y, z) -> z + sin(pi * x * y))
    g = chebfun(t -> t^2, [-1.5, 1.5])
    h_true = spherefun((x, y, z) -> (z + sin(pi * x * y))^2)
    h = g(f)
    @test norm(h - h_true) < tol

    # Composition with a CHEBFUN with three columns:
    G = chebfun(t -> [t^2, t, -t^2], [-1.5, 1.5])
    H_true = spherefunv((x, y, z) -> (z + sin(pi * x * y))^2,
                        (x, y, z) -> z + sin(pi * x * y), (x, y, z) -> -(z + sin(pi * x * y))^2)
    H = G(f)
    @test norm(H - H_true) < tol
end
