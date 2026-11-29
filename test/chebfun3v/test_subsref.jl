# Port of tests/chebfun3v/test_subsref.m
using Chebfun, Test, LinearAlgebra

@testset "chebfun3v/subsref" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb3Prefs.chebfun3eps

    # Test recursive subsref:
    f = chebfun3((x, y, z) -> sin(x * y * z))
    F = [f; f; f]

    G = F(1)
    exactCore = G.core

    @test norm(vec(exactCore) - vec(F(1).core)) < tol

    # Composition of a CHEBFUN3V (2 components) with three CHEBFUN3.
    f1 = chebfun3((x, y, z) -> x)
    f2 = chebfun3((x, y, z) -> y)
    f3 = chebfun3((x, y, z) -> z)
    G = chebfun3v((x, y, z) -> x + y, (x, y, z) -> y)
    H = G(f1, f2, f3)
    @test norm(H - G) < tol

    # Composition of a CHEBFUN3V (3 components) with three CHEBFUN3.
    f1 = chebfun3((x, y, z) -> x)
    f2 = chebfun3((x, y, z) -> y)
    f3 = chebfun3((x, y, z) -> z)
    G = chebfun3v((x, y, z) -> x + y, (x, y, z) -> y, (x, y, z) -> z)
    H = G(f1, f2, f3)
    @test norm(H - G) < tol

    # Composition of a CHEBFUN3V (2 components) with three CHEBFUN2.
    # needs chebfun2: chebfun2 / chebfun2v constructors, feval and norm
    @test_broken begin
        f1 = chebfun2((x, y) -> x)
        f2 = chebfun2((x, y) -> y)
        f3 = chebfun2((x, y) -> x + y)
        G = chebfun3v((x, y, z) -> x + y, (x, y, z) -> y + z, [-1, 1, -1, 1, -2, 2])
        H = G(f1, f2, f3)
        H_true = chebfun2v((x, y) -> x + y, (x, y) -> x + 2 * y)
        norm(H - H_true) < tol
    end

    # Composition of a CHEBFUN3V (3 components) with three CHEBFUN2.
    # needs chebfun2: chebfun2 / chebfun2v constructors, feval and norm
    @test_broken begin
        f1 = chebfun2((x, y) -> x)
        f2 = chebfun2((x, y) -> y)
        f3 = chebfun2((x, y) -> x + y)
        G = chebfun3v((x, y, z) -> x + y, (x, y, z) -> y + z, (x, y, z) -> x + z,
                      [-1, 1, -1, 1, -2, 2])
        H = G(f1, f2, f3)
        H_true = chebfun2v((x, y) -> x + y, (x, y) -> x + 2 * y, (x, y) -> 2 * x + y)
        norm(H - H_true) < tol
    end

    # Composition of a CHEBFUN3V with a CHEBFUN2V.
    # needs chebfun2: chebfun2v constructor, compose with a chebfun3 and norm
    @test_broken begin
        G = chebfun3v((x, y, z) -> 2 * x, (x, y, z) -> y - x, (x, y, z) -> z,
                      [-1, 1, -1, 1, -2, 2])
        F = chebfun2v((x, y) -> x, (x, y) -> y, (x, y) -> x + y)
        H = G(F)
        H_true = chebfun2v((x, y) -> 2 * x, (x, y) -> y - x, (x, y) -> x + y)
        norm(H - H_true) < tol
    end

    # Composition of a CHEBFUN3V with a CHEBFUN3V.
    G = chebfun3v((x, y, z) -> x + y + z, (x, y, z) -> x - y, [-2, 2, -2, 2, 0, 2])
    F = chebfun3v((x, y, z) -> 2 * x, (x, y, z) -> x + y, (x, y, z) -> z + 1)
    H = G(F)
    H_true = chebfun3v((x, y, z) -> 3 * x + y + z + 1, (x, y, z) -> x - y)
    @test norm(H - H_true) < tol

    # Test composition with one inf by 3 CHEBFUN:
    F = chebfun(t -> [t, t, t])
    G = chebfun3v((x, y, z) -> x + y + z, (x, y, z) -> x)
    H = G(F)
    H_true = chebfun(t -> [3 * t, t])
    @test norm(H - H_true) < tol

    # Test composition with three CHEBFUNs:
    f = chebfun(t -> t)
    G = chebfun3v((x, y, z) -> x + y + z, (x, y, z) -> x)
    H = G(f, f, f)
    H_true = chebfun(t -> [3 * t, t])
    @test norm(H - H_true) < tol

    # Test composition with a SPHEREFUNV:
    # needs spherefun: spherefunv constructor, compose and norm
    @test_broken begin
        f = spherefunv((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z)
        g = chebfun3v((x, y, z) -> x, (x, y, z) -> 2 * y, (x, y, z) -> z)
        h_true = spherefunv((x, y, z) -> x, (x, y, z) -> 2 * y, (x, y, z) -> z)
        h = g(f)
        norm(h - h_true) < tol
    end
end
