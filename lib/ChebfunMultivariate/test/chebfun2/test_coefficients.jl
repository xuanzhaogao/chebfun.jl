using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_coefficients.m
@testset "chebfun2/coefficients" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps
    kind = 2
    if pref.tech == ChebTech2
        kind = 2
    elseif pref.tech == ChebTech1
        kind = 1
    end
    n = 10
    f = chebpoly(n)
    g = chebpoly(n)
    h = chebfun2((x, y) -> f(x) * g(y))
    X = chebcoeffs2(h)
    @test abs(X[n+1, n+1] - 1) < tol
    X[n+1, n+1] = X[n+1, n+1] - 1
    @test opnorm(X) < tol
    # Are cheb2poly and cheb2polyval inverses?
    f = chebfun2((x, y) -> cos(x + y))
    lenc = length(f.cols)
    lenr = length(f.rows)
    xx, yy = chebfun2_chebpts2(lenc, lenr, [-1, 1, -1, 1], kind)
    vals = f(xx, yy)
    X = chebfun2_coeffs2vals(chebcoeffs2(f))
    @test opnorm(X - vals) < tol
end
