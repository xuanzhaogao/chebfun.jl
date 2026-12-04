# Port of tests/chebfun3v/test_vertcat.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3v/vertcat" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb3Prefs.chebfun3eps

    for dom in ([-1, 1, -1, 1, -1, 1], [-3, 2, -1, 2, -1, 1])
        f = chebfun3((x, y, z) -> cos(x * y * z), dom)
        F = [f; f]
        G = [f; f; f]
        H = [F; f]
        K = [f; F]
        Fc = F.components
        Gc = G.components
        @test norm(Fc[1] - f) < tol

        @test norm(Fc[2] - f) < tol

        @test norm(Gc[1] - f) < tol

        @test norm(Gc[2] - f) < tol

        @test norm(Gc[3] - f) < tol

        @test norm(G - H) < tol

        @test norm(G - K) < tol
    end
end
