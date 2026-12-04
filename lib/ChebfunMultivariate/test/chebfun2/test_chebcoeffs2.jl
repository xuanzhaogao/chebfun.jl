using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_chebcoeffs2.m
@testset "chebfun2/chebcoeffs2" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps
    # Rank-2 function
    n = 10
    m = 8
    Tn = chebpoly(n)
    Tm = chebpoly(m)
    f = Tn * Tn' + Tm * Tn'
    X = chebcoeffs2(f)
    Exact = zeros(n + 1, n + 1)
    Exact[n+1, n+1] = 1
    Exact[m+1, n+1] = 1
    @test opnorm(X - Exact) < tol
    # check inverses
    Z = chebfun2_vals2coeffs(chebpolyval2(f))
    @test opnorm(Z - Exact) < tol
    f = chebfun2((x, y) -> x + y)
    @test size(coeffs2(f, 2, 1)) == (2, 1)
end
