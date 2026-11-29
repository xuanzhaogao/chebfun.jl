# Port of tests/spherefunv/test_compose.m
using Chebfun, Test, LinearAlgebra, Random
@testset "spherefunv/compose" begin
    # Test COMPOSE().
    pref = chebfunpref()
    tol = 1e3 * pref.cheb2Prefs.chebfun2eps

    # needs chebfun3: chebfun3, chebfun3v (the checks switch on when the
    # chebfun3 component is merged).
    if !(isdefined(Chebfun, :chebfun3) && isdefined(Chebfun, :chebfun3v))
        @test_broken false
        @test_broken false
    else
        F = spherefunv((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z)
        g = chebfun3((x, y, z) -> x + y + z)
        h_true = spherefun((x, y, z) -> x + y + z)
        h = compose(F, g)
        @test norm(h - h_true) < tol

        G = chebfun3v((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z)
        H_true = spherefunv((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z)
        H = compose(F, G)
        @test norm(H - H_true) < tol
    end
end
