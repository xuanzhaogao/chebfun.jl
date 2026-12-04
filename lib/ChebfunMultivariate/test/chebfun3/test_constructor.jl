# Port of tests/chebfun3/test_constructor.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/constructor" begin
    pref = chebfunpref()
    tol = 1e2 * pref.cheb3Prefs.chebfun3eps

    # Can we make a chebfun3:
    ff = (x, y, z) -> cos(x + z) + sin(x * y * z)  # simple function
    fstr = "cos(x+z) + sin(x.*y.*z)"               # string version

    # Construct with the default domain:
    f1 = chebfun3(ff)
    f2 = chebfun3(ff, [-1, 1, -1, 1, -1, 1])
    @test norm(f1 - f2) < tol

    # Construct from a string:
    f3 = chebfun3(fstr)
    f4 = chebfun3(fstr, [-1, 1, -1, 1, -1, 1])
    @test norm(f1 - f3) < tol
    @test norm(f3 - f4) < tol

    # (MATLAB's handle @(x,y,z) f4(x,y,z) is vectorised.)
    f4v = VecOp((x, y, z) -> f4(x, y, z))
    f5 = chebfun3(f4v)
    @test norm(f3 - f5) < tol
    f5 = chebfun3(f4v, "fiberDim", 1)
    @test norm(f3 - f5) < tol
    f5 = chebfun3(f4v, "fiberDim", 2)
    @test norm(f3 - f5) < tol
    f5 = chebfun3(f4v, "fiberDim", 3)
    @test norm(f3 - f5) < tol

    # Check accuracy:
    g = (x, y, z) -> cos(x) * y * z + x * z * sin(y)
    f = chebfun3(g)
    @test abs(feval(f, 0.1, pi / 6, -0.3) - g(0.1, pi / 6, -0.3)) < tol

    # Check that multilinear rank is computed correct.
    g = (x, y, z) -> x * y * z + y^2 * z
    f = chebfun3(g)
    r1, r2, r3 = rank(f; nargout = 3) # The x-rank should be 2, the y-rank 2 and the z-rank 1.
    @test r1 == 2
    @test r2 == 2
    @test r3 == 1

    f = (x, y, z) -> 1 / (1 + x^2 * y^2 * z^2)
    ffch = chebfun3((x, y, z) -> f(x, y, z), [-2, 2, -2, 2, -2, 2])
    xx = ChebfunCore.linspace(-2, 2, 100)
    XX = [xx[j] for i in 1:100, j in 1:100, k in 1:100]   # meshgrid
    YY = [xx[i] for i in 1:100, j in 1:100, k in 1:100]
    ZZ = [xx[k] for i in 1:100, j in 1:100, k in 1:100]
    @test maximum(abs.(f.(XX, YY, ZZ) - ffch(XX, YY, ZZ))) < 1e5 * tol

    # Construct from a constant:
    f = chebfun3((x, y, z) -> 1, "vectorize")
    g = chebfun3(1)
    @test norm(f - g) < tol
    f = chebfun3((x, y, z) -> 1, "vectorize")
    g = chebfun3(1)
    @test norm(f - g) < tol

    # Test length of a chebfun3 in different directions:
    f = chebfun3((x, y, z) -> sin(80x + y + z))
    @test length(f.rows[:, 1]) < 50
    @test length(f.tubes[:, 1]) < 50

    # Test whether there is a huge overesimation in the length of a chebfun3:
    f = chebfun(x -> 1 / (1 + 25x^2))
    f2 = chebfun3((x, y, z) -> 1 / (1 + 25x^2))
    @test length(f2.rows) < length(f) + 20
end
