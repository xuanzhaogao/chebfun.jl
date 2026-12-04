using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_subsref.m
@testset "chebfun2/subsref" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps
    # Evaluation
    f = chebfun2((x, y) -> sin(x * (y - 0.1)), [-2, 2, -3, 4])
    @test norm(f(pi / 4, pi / 6) - sin(pi / 4 * (pi / 6 - 0.1))) < tol
    slice = chebfun(x -> sin(x * (pi / 6 - 0.1)), [-2, 2])
    slice2 = chebfun(x -> sin(x * (pi / 4 - 0.1)), [-2, 2])
    @test norm(f(:, [pi / 6, pi / 4]) - [slice slice2]') < tol
    slice = chebfun(y -> sin(pi / 4 * (y - 0.1)), [-3, 4])
    slice2 = chebfun(y -> sin(pi / 6 * (y - 0.1)), [-3, 4])
    @test norm(f(pi / 4, :) - slice) < tol
    @test norm(f([pi / 4, pi / 6], :) - [slice slice2]) < tol
    @test norm(f(:, :) - f) < tol
    # Test evaluation syntax for chebfun inputs.
    f = chebfun2((x, y) -> x * y)
    c1 = chebfun(t -> 1 + 0 * t)
    c2 = chebfun(t -> -0.3 + 0 * t)
    @test norm(f(c1, c2) + 0.3) < tol
    @test norm(f(c1 + im * c2) + 0.3) < tol
    @test norm(compose([c1 c2], f) - f(c1, c2)) < tol
    # GET properties
    f = chebfun2((x, y) -> x)
    @test norm(f.rows - chebfun(x -> x)) < tol
    @test norm(f.domain - [-1, 1, -1, 1]) < tol
    # Restriction
    f = chebfun2((x, y) -> sin(x * (y - 0.1)), [-2, 2, -3, 4])
    g = subsref(f, "{}", -1, 1, -0.5, 0.25)
    exact = chebfun2((x, y) -> sin(x * (y - 0.1)), [-1, 1, -0.5, 0.25])
    @test norm(g - exact) < 10 * tol
    # Evaluation of complex-valued Chebfun2 objects, #1956
    f = chebfun2(z -> z)
    @test norm(f(im) - im) < tol
    @test norm(f(1) - 1) < tol
    # Test chebfun2( chebfun2v ) composition.
    f = chebfun2((x, y) -> cos(x * y))
    F = chebfun2v((x, y) -> x, (x, y) -> y)
    @test norm(f(F) - f) < tol
    f = chebfun2((x, y) -> cos(x * y), [-3, 4, -2, 6])
    g = chebfun2((x, y) -> cos(x * y), [-2, 2, -2, 2])
    F = chebfun2v((x, y) -> x, (x, y) -> y, [-2, 2, -2, 2])
    @test norm(f(F) - g) < tol
    # Composition of a CHEBFUN2 with a CHEBFUN3V.
    F = chebfun3v((x, y, z) -> x, (x, y, z) -> y)
    g = chebfun2((x, y) -> x + y)
    h = g(F)
    h_true = chebfun3((x, y, z) -> x + y)
    @test norm(h - h_true) < tol
    # Composition g(f) of a CHEBFUN2 g with a complex CHEBFUN2 f, interpreted
    # as [real(f); imag(f)].
    f = chebfun2((x, y) -> x + im * y)
    g = chebfun2((x, y) -> x + y)
    h = g(f)
    h_true = g
    @test norm(h - h_true) < tol
    # Composition g(f) of a CHEBFUN2 g with a complex CHEBFUN3 f, interpreted
    # as [real(f); imag(f)].
    f = chebfun3((x, y, z) -> x + im * y)
    g = chebfun2((x, y) -> x + y)
    h = g(f)
    h_true = chebfun3((x, y, z) -> x + y)
    @test norm(h - h_true) < tol
    # Composition g(f) of a CHEBFUN2 g with a real CHEBFUN3 f, interpreted as
    # [real(f); imag(f)].
    f = chebfun3((x, y, z) -> x)
    g = chebfun2((x, y) -> x + y)
    h = g(f)
    h_true = chebfun3((x, y, z) -> x)
    @test norm(h - h_true) < tol
    # Composition g(f1, f2) of a CHEBFUN2 g and two CHEBFUN3.
    f1 = chebfun3((x, y, z) -> x)
    f2 = chebfun3((x, y, z) -> y)
    g = chebfun2((x, y) -> x + y)
    h = g(f1, f2)
    h_true = chebfun3((x, y, z) -> x + y)
    @test norm(h - h_true) < tol
    # Composition g(f1, f2) of a CHEBFUN2 g and two CHEBFUN2.
    f1 = chebfun2((x, y) -> x)
    f2 = chebfun2((x, y) -> y)
    g = chebfun2((x, y) -> x + y)
    h = g(f1, f2)
    h_true = chebfun2((x, y) -> x + y)
    @test norm(h - h_true) < tol
    # Test composition with one inf by 2 CHEBFUN:
    F = chebfun(t -> [t, t])
    g = chebfun2((x, y) -> x + y)
    h = g(F)
    h_true = chebfun(t -> 2 * t)
    @test norm(h - h_true) < tol
    # Test composition with two CHEBFUNs:
    f = chebfun(t -> t)
    g = chebfun2((x, y) -> x + y)
    h = g(f, f)
    h_true = chebfun(t -> 2 * t)
    @test norm(h - h_true) < tol
    # Test composition with a complex-valued CHEBFUN:
    f = chebfun(t -> t + 2im * t)
    g = chebfun2((x, y) -> x + y)
    h = g(f)
    h_true = chebfun(t -> 3 * t)
    @test norm(h - h_true) < tol
    # Test composition with a SPHEREFUN:
    f = spherefun((x, y, z) -> x + y + z)
    g = chebfun2((x, y) -> x + y, [-2, 2, -2, 2])
    h = g(f)
    @test norm(h - f) < tol
    # Test composition with a DISKFUN / DISKFUNV:
    f = diskfun((x, y) -> x + y)
    g = chebfun2((x, y) -> x^2 + y, [-2, 2, -2, 2])
    h = g(f)
    h_true = diskfun((x, y) -> (x + y)^2)
    @test norm(h - h_true) < tol
    F = diskfunv((x, y) -> x, (x, y) -> y)
    g = chebfun2((x, y) -> x + y)
    h = g(F)
    h_true = diskfun((x, y) -> x + y)
    @test norm(h - h_true) < tol
end
