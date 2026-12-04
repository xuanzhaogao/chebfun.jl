# Port of tests/chebfun3/test_coefficients.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra
using ChebfunCore: vals2coeffs, coeffs2vals

@testset "chebfun3/coefficients" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb3Prefs.chebfun3eps
    kind = pref.tech === ChebTech1 ? 1 : 2

    n = 10
    f = chebpoly(n)
    g = chebpoly(n)
    h = chebpoly(n)
    # (MATLAB @(x,y,z) f(x).*g(y).*h(z) is vectorised.)
    ev(F, X) = reshape(feval(F, vec(X)), size(X))
    k = chebfun3(VecOp((x, y, z) -> ev(f, x) .* ev(g, y) .* ev(h, z)))
    X = chebcoeffs3(k)
    @test abs(X[n+1, n+1, n+1] - 1) < tol
    X[n+1, n+1, n+1] = X[n+1, n+1, n+1] - 1
    @test norm(vec(X)) < tol

    # Are cheb2poly and cheb2polyval inverses?
    f = chebfun3((x, y, z) -> cos(x + y + z))
    lenCols = length(f.cols)
    lenRows = length(f.rows)
    lenTubes = length(f.tubes)
    xx, yy, zz = chebpts3(lenCols, lenRows, lenTubes, [-1, 1, -1, 1, -1, 1], kind)
    vals = f(xx, yy, zz)
    X = coeffs2vals(ChebFun3, chebcoeffs3(f))
    @test norm(vec(X) - vec(vals)) < tol
end
