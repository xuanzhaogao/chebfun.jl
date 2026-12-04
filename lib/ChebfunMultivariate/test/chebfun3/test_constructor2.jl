# Port of tests/chebfun3/test_constructor2.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun3/constructor2" begin
    pref = chebfunpref()
    tol = 1e2 * pref.cheb3Prefs.chebfun3eps

    # Test building Chebfun3 objects from sample data:
    exactCoeffs = rand(3, 3, 3)
    constructorCoeffs = chebcoeffs3(chebfun3(exactCoeffs, "coeffs"))
    @test norm(vec(exactCoeffs) - vec(constructorCoeffs)) < 10 * tol

    exactCoeffs = rand(4, 4, 4)
    constructorCoeffs = chebcoeffs3(chebfun3(exactCoeffs, "coeffs"))
    @test norm(vec(exactCoeffs) - vec(constructorCoeffs)) < 10 * tol

    # Make a chebfun3 based on TRIGTECH by calling the 'trig' flag:
    f1 = chebfun3((x, y, z) -> cos(pi * x) * sin(pi * y) * cos(pi * z), "trig")
    f2 = chebfun3((x, y, z) -> cos(pi * x) * sin(pi * y) * cos(pi * z), [-1, 1, -1, 1, -1, 1], "trig")
    @test norm(f1 - f2) < tol

    ff = (x, y, z) -> cos(pi * cos(pi * x) + pi * sin(pi * y) + pi * cos(pi * z))
    f1 = chebfun3(ff, "trig")
    f2 = chebfun3(ff, [-1, 1, -1, 1, -1, 1], "trig")
    @test norm(f1 - f2) < 10 * tol

    # Check underlying tech is a TRIGTECH:
    @test get(f1.cols.funs[1], "tech") === TrigTech
    @test get(f1.rows.funs[1], "tech") === TrigTech
    @test get(f1.tubes.funs[1], "tech") === TrigTech

    # Make sure the 'periodic' flag works as well:
    f1 = chebfun3(ff, "periodic")
    f2 = chebfun3(ff, [-1, 1, -1, 1, -1, 1], "periodic")
    @test norm(f1 - f2) < 10 * tol

    # Check underlying tech is a TRIGTECH:
    @test get(f1.cols.funs[1], "tech") === TrigTech
    @test get(f1.rows.funs[1], "tech") === TrigTech
    @test get(f1.tubes.funs[1], "tech") === TrigTech

    # Test making a chebfun3 from a scalar coefficient:
    f = chebfun3(1, "coeffs")
    @test norm(f - 1) < tol

    # Test passing an 'eps' value. Make sure it affects both rank and lengths.
    ff = (x, y, z) -> -x * sin(sqrt(x + 15 + 2y + 3z))
    f = chebfun3(ff)
    fEps = chebfun3(ff, "eps", 1e-8)
    m, n, p = length(f; nargout = 3)
    mEps, nEps, pEps = length(fEps; nargout = 3)
    @test mEps < m && nEps < n && pEps < p
    r1, r2, r3 = rank(f; nargout = 3)
    r1Eps, r2Eps, r3Eps = rank(fEps; nargout = 3)
    @test r1Eps < r1 && r2Eps < r2 && r3Eps < r3

    # Construct from a string of constant type:
    f = chebfun3("pi")
    @test f(0, 0, 0) - pi < tol

    # Construct from a string of a univariate function
    f = chebfun3("cos(alpha)")
    @test f(0, 0, 0) - cos(0) < tol

    # Construct from a string of a bivariate function
    f = chebfun3("x+y")
    @test f(0.25, 0.5, 0) - 0.75 < tol

    # Construct from a string of a trivariate function
    f = chebfun3("cos(x+y+z)")
    @test f(0.25, 0.5, -0.3) - cos(0.25 + 0.5 - 0.3) < tol

    # Test that the 'equi' flag outputs an error message if used for
    # adaptive construction of a chebfun3.
    err = try
        chebfun3((x, y, z) -> z * x^2 * exp(sin(x + y)), "equi")
        nothing
    catch ME
        ME
    end
    @test err isa ChebfunError && err.identifier == "CHEBFUN:CHEBFUN3:constructor:equi"
end
