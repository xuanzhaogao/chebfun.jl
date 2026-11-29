# Port of tests/chebfun3t/test_constructor.m
using Chebfun, Test, LinearAlgebra
using Chebfun: linspace

@testset "chebfun3t/constructor" begin
    # This tests the chebfun3t constructor.
    pref = chebfunpref()
    tol = 1e2 * pref.cheb3Prefs.chebfun3eps

    # MATLAB [xx, yy, zz] = meshgrid(x) (y varies along dim 1, x along dim 2).
    meshgrid3(x) = ([x[j] for i in eachindex(x), j in eachindex(x), k in eachindex(x)],
                    [x[i] for i in eachindex(x), j in eachindex(x), k in eachindex(x)],
                    [x[k] for i in eachindex(x), j in eachindex(x), k in eachindex(x)])

    # Can we make a chebfun3t?
    ff = (x, y, z) -> cos(x + z) + sin(x * y * z)   # simple function
    fstr = "cos(x+z) + sin(x.*y.*z)"                 # string version

    # Construct with the default domain:
    f1 = chebfun3t(ff)
    f2 = chebfun3t(ff, [-1, 1, -1, 1, -1, 1])

    xx, yy, zz = meshgrid3(linspace(-1, 1, 100))
    @test maximum(abs.(f1(xx, yy, zz) - ff.(xx, yy, zz))) < tol
    @test maximum(abs.(f2(xx, yy, zz) - ff.(xx, yy, zz))) < tol
    @test maximum(abs.(f1(xx, yy, zz) - f2(xx, yy, zz))) < tol

    # Construct from a string:
    f3 = chebfun3t(fstr)
    f4 = chebfun3t(fstr, [-1, 1, -1, 1, -1, 1])
    @test maximum(abs.(f1(xx, yy, zz) - f3(xx, yy, zz))) < tol
    @test maximum(abs.(f3(xx, yy, zz) - f4(xx, yy, zz))) < tol

    # Check accuracy:
    g = (x, y, z) -> cos(x) * y * z + x * z * sin(y)
    f = chebfun3t(g)
    @test abs(feval(f, 0.1, pi / 6, -0.3) - g(0.1, pi / 6, -0.3)) < tol

    f = (x, y, z) -> 1 / (1 + x^2 * y^2 * z^2)
    ffch = chebfun3t((x, y, z) -> f(x, y, z), [-2, 2, -2, 2, -2, 2])
    xx, yy, zz = meshgrid3(linspace(-2, 2, 100))
    @test maximum(abs.(f.(xx, yy, zz) - ffch(xx, yy, zz))) < tol

    # Test length of a chebfun3t in different directions:
    f = chebfun3t((x, y, z) -> sin(80 * x + y + z))
    @test size(f.coeffs, 2) < 50
    @test size(f.coeffs, 3) < 50

    # Make sure there is no huge overesimation in the length of chebfun3t objects:
    f = chebfun(x -> 1 / (1 + 25 * x^2))
    f2 = chebfun3t((x, y, z) -> 1 / (1 + 25 * x^2))
    @test size(f2.coeffs, 2) < length(f) + 20
end
