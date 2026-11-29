# Port of tests/chebfun2v/test_subsref.m
# Test Chebfun2v subsref() command.
using Chebfun, Test, LinearAlgebra, Random

@testset "chebfun2v/subsref" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps

    # Test recursive subsref:
    f = chebfun2((x, y) -> sin(x * y))
    F = [f; f; f]

    G = F(1)
    exact = G.pivotValues

    @test norm(exact - F(1).pivotValues) < tol

    # Composition of a CHEBFUN2V (2 components) with two CHEBFUN2 objects.
    f1 = chebfun2((x, y) -> x + 1)
    f2 = chebfun2((x, y) -> 2 * y)
    G = chebfun2v((x, y) -> x + y, (x, y) -> x - y, [0, 2, -2, 2])
    H = G(f1, f2)
    H_true = chebfun2v((x, y) -> x + 2 * y + 1, (x, y) -> x - 2 * y + 1)
    @test norm(H - H_true) < tol
    @test norm(H(1, 1) - [4; 0;;]) < tol

    # Composition of a CHEBFUN2V (3 components) with two CHEBFUN2 objects.
    f1 = chebfun2((x, y) -> x + 1)
    f2 = chebfun2((x, y) -> 2 * y)
    G = chebfun2v((x, y) -> x + y, (x, y) -> x - y, (x, y) -> x * y, [0, 2, -2, 2])
    H = G(f1, f2)
    H_true = chebfun2v((x, y) -> x + 2 * y + 1, (x, y) -> x - 2 * y + 1,
                       (x, y) -> 2 * (x + 1) * y)
    @test norm(H - H_true) < tol

    if isdefined(Chebfun, :chebfun3) && isdefined(Chebfun, :chebfun3v)
        # Composition of a CHEBFUN2V with two CHEBFUN3 objects.
        f1 = Chebfun.chebfun3((x, y, z) -> x)
        f2 = Chebfun.chebfun3((x, y, z) -> y + z)
        G = chebfun2v((x, y) -> x, (x, y) -> y, (x, y) -> x + y, [-1, 1, -2, 2])
        H = G(f1, f2)
        H_true = Chebfun.chebfun3v((x, y, z) -> x, (x, y, z) -> y + z, (x, y, z) -> x + y + z)
        @test norm(H - H_true) < tol
    else
        # needs chebfun3: chebfun3, chebfun3v (check 5)
        @test_broken false
    end

    # Composition of a CHEBFUN2V (2 components) with a CHEBFUN2V.
    F = chebfun2v((x, y) -> x, (x, y) -> y)
    G = chebfun2v((x, y) -> x + y, (x, y) -> x - y)
    H = G(F)
    @test norm(H - G) < tol

    # Composition of a CHEBFUN2V (3 components) with a CHEBFUN2V.
    F = chebfun2v((x, y) -> x, (x, y) -> y)
    G = chebfun2v((x, y) -> x + y, (x, y) -> x - y, (x, y) -> x * y)
    H = G(F)
    @test norm(H - G) < tol

    if isdefined(Chebfun, :chebfun3) && isdefined(Chebfun, :chebfun3v)
        # Composition of a CHEBFUN2V (2 components) with a CHEBFUN3V.
        F = Chebfun.chebfun3v((x, y, z) -> x, (x, y, z) -> y + z)
        G = chebfun2v((x, y) -> x + y, (x, y) -> x - y, [-1, 1, -2, 2])
        H = G(F)
        H_true = Chebfun.chebfun3v((x, y, z) -> x + y + z, (x, y, z) -> x - y - z)
        @test norm(H - H_true) < tol

        # Composition of a CHEBFUN2V (3 components) with a CHEBFUN3V.
        F = Chebfun.chebfun3v((x, y, z) -> x, (x, y, z) -> y + z)
        G = chebfun2v((x, y) -> x + y, (x, y) -> x - y, (x, y) -> x * y, [-1, 1, -2, 2])
        H = G(F)
        H_true = Chebfun.chebfun3v((x, y, z) -> x + y + z, (x, y, z) -> x - y - z,
                                   (x, y, z) -> x * (y + z))
        @test norm(H - H_true) < tol
    else
        # needs chebfun3: chebfun3v (checks 8-9)
        @test_broken false
    end

    # Composition of a CHEBFUN2V with a CHEBFUN2, which will be interpreted as
    # the CHEBFUN2V [real(f); imag(f)].  (Regardless if f is real or complex.)
    f = chebfun2((x, y) -> x + 1im * y)
    G = chebfun2v((x, y) -> x, (x, y) -> y, (x, y) -> x + y)
    H = G(f)
    @test norm(H - G) < tol

    # With real f:
    f = chebfun2((x, y) -> x)
    G = chebfun2v((x, y) -> x, (x, y) -> y, (x, y) -> x + y)
    H = G(f)
    H_true = chebfun2v((x, y) -> x, (x, y) -> 0 * x, (x, y) -> x)
    @test norm(H - H_true) < tol

    if isdefined(Chebfun, :chebfun3) && isdefined(Chebfun, :chebfun3v)
        # Composition of a CHEBFUN2V with a CHEBFUN3, which will be interpreted
        # as the CHEBFUN3V [real(f); imag(f)].  (Regardless if f is real or
        # complex.)
        f = Chebfun.chebfun3((x, y, z) -> x + y + 1im * z)
        G = chebfun2v((x, y) -> x, (x, y) -> y, (x, y) -> x + y, [-2, 2, -1, 1])
        H = G(f)
        H_true = Chebfun.chebfun3v((x, y, z) -> x + y, (x, y, z) -> z, (x, y, z) -> x + y + z)
        @test norm(H - H_true) < tol

        # With real f:
        f = Chebfun.chebfun3((x, y, z) -> x + y)
        G = chebfun2v((x, y) -> x, (x, y) -> y, (x, y) -> x + y, [-2, 2, -2, 2])
        H = G(f)
        H_true = Chebfun.chebfun3v((x, y, z) -> x + y, (x, y, z) -> 0 * y, (x, y, z) -> x + y)
        @test norm(H - H_true) < tol
    else
        # needs chebfun3: chebfun3, chebfun3v (checks 12-13)
        @test_broken false
    end

    # Test composition with one inf by 2 CHEBFUN:
    F = chebfun(t -> [t, t])
    G = chebfun2v((x, y) -> x + y, (x, y) -> x)
    H = G(F)
    t = chebfun(t -> t)
    H_true = [2 * t t]
    @test norm(H - H_true) < tol

    # Test composition with two CHEBFUNs:
    f = chebfun(t -> t)
    G = chebfun2v((x, y) -> x + y, (x, y) -> x)
    H = G(f, f)
    H_true = [2 * f f]
    @test norm(H - H_true) < tol

    # Test composition with a complex-valued CHEBFUN:
    f = chebfun(t -> t + 1im * t)
    G = chebfun2v((x, y) -> x + y, (x, y) -> x)
    H = G(f)
    t = chebfun(t -> t)
    H_true = [2 * t t]
    @test norm(H - H_true) < tol

    if isdefined(Chebfun, :spherefun) && isdefined(Chebfun, :spherefunv)
        # Test composition with a SPHEREFUN:
        f = Chebfun.spherefun((x, y, z) -> x)
        G = chebfun2v((x, y) -> x + y, (x, y) -> 2 * x, (x, y) -> y^2)
        H = G(f)
        H_true = Chebfun.spherefunv((x, y, z) -> x, (x, y, z) -> 2 * x, (x, y, z) -> 0 * x)
        @test norm(H - H_true) < tol
    else
        # needs spherefun: spherefun, spherefunv (check 17)
        @test_broken false
    end

    if isdefined(Chebfun, :diskfun) && isdefined(Chebfun, :diskfunv)
        # Test composition with a DISKFUN:
        f = Chebfun.diskfun((x, y) -> x + y)
        G = chebfun2v((x, y) -> x, (x, y) -> y, [-2, 2, -2, 2])
        H = G(f)
        H_true = Chebfun.diskfunv((x, y) -> x + y, (x, y) -> 0 * x)
        @test norm(H - H_true) < tol

        # Test composition with a DISKFUNV:
        F = Chebfun.diskfunv((x, y) -> x, (x, y) -> y)
        G = chebfun2v((x, y) -> x + y, (x, y) -> x - y)
        H = G(F)
        H_true = Chebfun.diskfunv((x, y) -> x + y, (x, y) -> x - y)
        @test norm(H - H_true) < tol
    else
        # needs diskfun: diskfun, diskfunv (checks 18-19)
        @test_broken false
    end
end
