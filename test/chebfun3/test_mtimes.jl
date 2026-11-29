# Port of tests/chebfun3/test_mtimes.m
using Chebfun, Test, LinearAlgebra

@testset "chebfun3/mtimes" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb3Prefs.chebfun3eps
    fDom = [-1, 1, 0, 2, -4, -2]
    f = chebfun3((x, y, z) -> x + cos(y + 2z), fDom)
    c = 10
    h = f * c
    hExact = chebfun3((x, y, z) -> c * (x + cos(y + 2z)), fDom)
    @test norm(hExact - h) < tol

    # needs chebfun2: the result of CHEBFUN3 * CHEBFUN is a chebfun2
    @test_broken begin
        g1D = chebfun(x -> 2x + 3)
        h = f * g1D
        hExact = chebfun2((y, z) -> 4 / 3 + 6 * cos(y + 2z), fDom[3:6])
        norm(hExact - h) < tol
    end

    # needs chebfun2: chebfun2 constructor
    @test_broken begin
        gDom = [-1, 1, 3, 5]
        g2D = chebfun2((x, t) -> x + t, gDom)
        h = f * g2D
        hExact = chebfun3((t, y, z) -> 2 / 3 + 2t * cos(y + 2z), [gDom[3:4]; fDom[3:6]])
        norm(hExact - h) < tol
    end

    g3D = chebfun3((x, y, z) -> x + y + z)
    @test_throws ChebfunError f * g3D
end
