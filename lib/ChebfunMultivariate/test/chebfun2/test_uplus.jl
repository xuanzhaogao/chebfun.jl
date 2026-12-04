using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_uplus.m
@testset "chebfun2/uplus" begin
    pref = chebfunpref()
    tol = 1e5 * pref.cheb2Prefs.chebfun2eps
    D = [-1 1 -1 1; -2 2 -2 2; -1 pi 0 2*pi]
    for r in 1:size(D, 1)
        f = chebfun2((x, y) -> cos(x * y), D[r, :])
        uplusF = f
        tolr = norm(D[r, :], Inf) * tol
        @test norm(f - uplusF) < tolr
        @test norm(+f - uplusF) < tolr
    end
end
