# Port of tests/chebfun3/test_sin.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/sin" begin
    pref = chebfunpref()
    tol = 1e2 * pref.cheb3Prefs.chebfun3eps

    f = chebfun3((x, y, z) -> sin(x + y + z))
    @test abs(f(0.1, 0.2, 0.3) - sin(0.6)) < tol
    f2 = sin(f)
    @test abs(f2(0.2, 0.2, 0.2) - sin(sin(0.6))) < tol
    # (MATLAB's handle @(x,y,z) sin(f(x,y,z)) is vectorised.)
    fv = VecOp((x, y, z) -> sin.(f(x, y, z)))
    f2 = chebfun3(fv)
    @test abs(f2(0.2, 0.2, 0.2) - sin(sin(0.6))) < tol
    f2 = chebfun3(fv, "fiberDim", 1)
    @test abs(f2(0.2, 0.2, 0.2) - sin(sin(0.6))) < tol
    f2 = chebfun3(fv, "fiberDim", 2)
    @test abs(f2(0.2, 0.2, 0.2) - sin(sin(0.6))) < tol
    f2 = chebfun3(fv, "fiberDim", 3)
    @test abs(f2(0.2, 0.2, 0.2) - sin(sin(0.6))) < tol

    d = [1, 3, 1, 3, 1, 3]
    x = chebfun3((x, y, z) -> x, d)
    y = chebfun3((x, y, z) -> y, d)
    z = chebfun3((x, y, z) -> z, d)
    f3 = sin(2 * x + 3 * y + z)
    @test abs(f3(1, 2, 3) - sin(11)) < tol

    f4 = chebfun3((x, y, z) -> sin(2x + 3y), [-pi, pi, -pi, pi, -pi, pi], "trig")
    @test abs(sin(f4(1, 1, 1)) - sin(sin(5))) < tol

    ep = 1e-8
    tol2 = 1e2 * ep
    f5 = chebfun3((x, y, z) -> exp(x * y * z), "eps", ep)
    @test abs(sin(f5(0.5, 0.5, 0.5)) - sin(exp(0.125))) < tol2
end
