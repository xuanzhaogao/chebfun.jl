using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_constructor2.m
@testset "chebfun2/constructor2" begin
    pref = chebfunpref()
    tol = 1e2 * pref.cheb2Prefs.chebfun2eps
    # Test building Chebfun2 objects from sample data:
    seedRNG(0)
    r = rand(3, 3)
    @test opnorm(r - chebcoeffs2(chebfun2(r, "coeffs"))) < 10 * tol
    r = rand(4, 4)
    @test opnorm(r - chebcoeffs2(chebfun2(r, "coeffs"))) < 10 * tol
    r = rand(4, 4)
    @test opnorm(r - chebpolyval2(chebfun2(r))) < 10 * tol
    g = (x, y) -> exp(-((x + pi)^2 + y^2) / max(1 - ((x + pi)^2 + y^2), 0))
    f = chebfun2(g, [-pi, pi, -pi, pi])
    xx, yy = meshgrid(linspace(-pi, pi, 1001))
    err = g.(xx, yy) - f(xx, yy)
    @test norm(vec(err), Inf) < 2e7 * tol
    # Make a chebfun2 based on TRIGTECH by calling the 'trig' flag:
    f1 = chebfun2((x, y) -> cos(pi * x) * sin(pi * y), "trig")
    f2 = chebfun2((x, y) -> cos(pi * x) * sin(pi * y), [-1, 1, -1, 1], "trig")
    @test norm(f1 - f2) < tol
    f1 = chebfun2((x, y) -> cos(pi * cos(pi * x) + pi * sin(pi * y)), "trig")
    f2 = chebfun2((x, y) -> cos(pi * cos(pi * x) + pi * sin(pi * y)), [-1, 1, -1, 1], "trig")
    @test norm(f1 - f2) < 10 * tol
    # Check underlying tech is a TRIGTECH:
    techRow = get(f1.cols.funs[1], "tech")
    techCol = get(f1.rows.funs[1], "tech")
    @test techRow == TrigTech
    @test techCol == TrigTech
    # Make sure the 'periodic' flag works as well:
    f1 = chebfun2((x, y) -> cos(pi * cos(pi * x) + pi * sin(pi * y)), "periodic")
    f2 = chebfun2((x, y) -> cos(pi * cos(pi * x) + pi * sin(pi * y)), [-1, 1, -1, 1], "periodic")
    @test norm(f1 - f2) < 10 * tol
    # Check underlying tech is a TRIGTECH:
    techRow = get(f1.cols.funs[1], "tech")
    techCol = get(f1.rows.funs[1], "tech")
    @test techRow == TrigTech
    @test techCol == TrigTech
    # Test making a chebfun2 from a scalar coefficient:
    f = chebfun2(1, "coeffs")
    @test norm(f - 1) < tol
    f = chebfun2("x")
    z = 0.5 + sqrt(3) / 3 * im
    @test norm(f(real(z), imag(z)) - z) < tol
    # Test making a chebfun2 with a fixed length:
    m = 8
    n = 10
    f = chebfun2((x, y) -> cos(x * y), [m, n])
    mF, nF = length(f; nargout = 2)
    @test mF == m && nF == n
    # Test making a chebfun2 with a fixed rank
    r = 5
    f = chebfun2((x, y) -> exp(cos(x * y)), r)
    @test rank(f) == r
    # Test making a chebfun2 with fixed rank and length
    r = 2
    m = 8
    n = 10
    f = chebfun2((x, y) -> exp(cos(x * y)), r, [m, n])
    mF, nF = length(f; nargout = 2)
    @test rank(f) == r && mF == m && nF == n
    # Reverse the previous calling sequence.
    f = chebfun2((x, y) -> exp(cos(x * y)), [m, n], r)
    mF, nF = length(f; nargout = 2)
    @test rank(f) == r && mF == m && nF == n
    # Test making a chebfun2 with fixed rank and domain
    dom = [-1.5, 1.5, -0.5, 0.75]
    r = 3
    f = chebfun2((x, y) -> exp(cos(x * y)), dom, r)
    @test rank(f) == r && all(f.domain .== dom)
    # Reverse the previous calling sequence.
    f = chebfun2((x, y) -> exp(cos(x * y)), r, dom)
    @test rank(f) == r && all(f.domain .== dom)
    # Test making a chebfun2 with fixed domain, fixed length, and rank
    dom = [-1.5, 1.5, -0.5, 0.75]
    r = 3
    m = 20
    n = 37
    f = chebfun2((x, y) -> exp(cos(x * y)), dom, [m, n], r)
    mF, nF = length(f; nargout = 2)
    @test rank(f) == r && all(f.domain .== dom) && mF == m && nF == n
    # Test construction from a chebfun2 with fixed rank and length gives
    # correct results.
    g = chebfun2((x, y) -> exp(cos(x * y)))
    r = 2
    m = 8
    n = 10
    f = chebfun2(g, r, [m, n])
    mF, nF = length(f; nargout = 2)
    @test rank(f) == r && mF == m && nF == n
    # Test construction from a chebfun2 with fixed length and domain
    # correct results.
    m = 8
    n = 10
    f = chebfun2((x, y) -> exp(cos(x * y)), [m, n], dom)
    mF, nF = length(f; nargout = 2)
    @test all(f.domain .== dom) && mF == m && nF == n
    # Reverse
    m = 8
    n = 10
    f = chebfun2((x, y) -> exp(cos(x * y)), dom, [m, n])
    mF, nF = length(f; nargout = 2)
    @test all(f.domain .== dom) && mF == m && nF == n
    # Test that the 'equi' flag outputs an error message if used for
    # adaptive construction of a chebfun2.
    try
        f = chebfun2((x, y) -> sin(x) * sin(y), "equi")
        @test false
    catch ME
        @test ME isa ChebfunError && ME.identifier == "CHEBFUN:CHEBFUN2:constructor:equi"
    end
    # Test building a chebfun2 from univariate data:
    r = rand(2) # Constant in x
    @test norm(r - vec(chebpolyval2(chebfun2(r)))) < 10 * tol
    r = rand(1, 2) # Constant in y
    @test norm(r - chebpolyval2(chebfun2(r))) < 10 * tol
end
