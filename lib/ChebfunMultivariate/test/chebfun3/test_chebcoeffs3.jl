# Port of tests/chebfun3/test_chebcoeffs3.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra
using ChebfunCore: vals2coeffs, coeffs2vals

@testset "chebfun3/chebcoeffs3" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb3Prefs.chebfun3eps

    # Create a rank-(3,3,3) function:
    m = 8
    n = 10
    p = 5
    Tm = chebpoly(m)
    Tn = chebpoly(n)
    Tp = chebpoly(p)
    f = outerProd(Tm, Tm, Tm) + outerProd(Tn, Tn, Tn) + outerProd(Tp, Tp, Tp)

    # Expected tensor of coefficients for f.  (MATLAB: zeros(m+1, n+1, p+1)
    # is grown to 11 x 11 x 11 by the assignment coeffsExact(n+1, n+1, n+1).)
    function exactCoeffs()
        c = zeros(n + 1, n + 1, n + 1)
        c[m+1, m+1, m+1] = 1
        c[n+1, n+1, n+1] = 1
        c[p+1, p+1, p+1] = 1
        return c
    end

    fCoeffs = chebcoeffs3(f)
    coeffsExact = exactCoeffs()
    @test norm(vec(fCoeffs) - vec(coeffsExact)) < tol

    # Check the same with coeffs3 instead of chebcoeffs3:
    fCoeffs = coeffs3(f)
    @test norm(vec(fCoeffs) - vec(coeffsExact)) < tol

    # check the reverse:
    C = vals2coeffs(ChebFun3, chebpolyval3(f))
    @test norm(vec(C) - vec(coeffsExact)) < tol

    # Check that it works for multiple outputs also:
    core, cols_coeffs, rows_coeffs, tubes_coeffs = chebcoeffs3(f; nargout = 4)
    fCoeffs = txm(ChebFun3, txm(ChebFun3, txm(ChebFun3, core, cols_coeffs, 1), rows_coeffs, 2),
                  tubes_coeffs, 3)
    @test norm(vec(fCoeffs) - vec(coeffsExact)) < tol

    # Check that coeffs3 also works for multiple outputs also:
    core, cols_coeffs, rows_coeffs, tubes_coeffs = coeffs3(f; nargout = 4)
    fCoeffs = txm(ChebFun3, txm(ChebFun3, txm(ChebFun3, core, cols_coeffs, 1), rows_coeffs, 2),
                  tubes_coeffs, 3)
    @test norm(vec(fCoeffs) - vec(coeffsExact)) < tol
end
