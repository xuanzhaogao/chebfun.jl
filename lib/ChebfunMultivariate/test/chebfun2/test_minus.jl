using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_minus.m
@testset "chebfun2/minus" begin
    pref = chebfunpref()
    tol = 1e5 * pref.cheb2Prefs.chebfun2eps
    D = [-1 1 -1 1; -2 2 -2 2; -1 pi 0 2*pi]
    for r in 1:size(D, 1)
        f = chebfun2((x, y) -> cos(x * y), D[r, :])
        g = chebfun2((x, y) -> x + y + x * y, D[r, :])
        FminusG = chebfun2((x, y) -> cos(x * y) - (x + y + x * y), D[r, :])
        tolr = norm(D[r, :], Inf) * tol
        @test norm((f - g) - FminusG) < 10 * tolr
    end
end
