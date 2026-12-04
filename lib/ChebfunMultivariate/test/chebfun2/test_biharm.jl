using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_biharm.m
@testset "chebfun2/biharm" begin
    pref = chebfunpref()
    tol = 1e6 * pref.cheb2Prefs.chebfun2eps
    # Function to be used:
    ff = (x, y) -> x^2 * y^2
    # Bihamrmonic operator applied to ff:
    f = chebfun2(ff)
    fB = biharm(f)
    # Exact solution:
    gg = (x, y) -> 8
    g = chebfun2(gg)
    # Compare:
    @test norm(fB - g) < tol
end
