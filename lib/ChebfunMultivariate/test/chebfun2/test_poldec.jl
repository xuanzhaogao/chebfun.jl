using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_poldec.m
@testset "chebfun2/poldec" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps
    f = chebfun2((x, y) -> exp(x * y))
    U, H = poldec(f)
    # check that U is partial isometry
    @test sum(abs.(svdvals(U) .- 1)) < tol
    # check that residual is small
    @test norm(U * H - f) < tol
end
