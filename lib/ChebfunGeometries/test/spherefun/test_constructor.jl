# Port of tests/spherefun/test_constructor.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
using ChebfunCore: linspace, mexp, ChebfunError
using ChebfunMultivariate: _sa_meshgrid as meshgrid

# nargin(f) = 2, then we are already on the sphere, if nargin(f) = 3,
# then do change of variables:
function _test_sph_constructor_redefine(f)
    if ChebfunGeometries._spherefun_nargin(f) == 3
        # Wrap f so it can be evaluated in spherical coordinates
        return (lam, th) -> spherefun_sphf2cartf(f, lam, th, 0)
    end
    return f
end

function _test_sph_constructor_SampleError(h, g)
    m = 6
    n = m
    x = trigpts(2 * n, [-pi, pi])
    y = linspace(0, pi, m)
    L2, T2 = meshgrid(x, y)
    F = h.(L2, T2)
    approx = fevalm(g, x, y)
    return norm(vec(F) - vec(approx), Inf)
end

@testset "spherefun/constructor" begin
    redefine = _test_sph_constructor_redefine
    SampleError = _test_sph_constructor_SampleError

    # Get tolerance:
    tol = 2e3 * chebfunpref().cheb2Prefs.chebfun2eps

    f = (x, y, z) -> x^2 + y^2 + z^2
    f = redefine(f)
    g = spherefun(f)
    @test SampleError(f, g) < tol

    f = (x, y, z) -> mexp(-cos(pi * (x + y + z)))
    f = redefine(f)
    g = spherefun(f)
    @test SampleError(f, g) < tol

    f = (x, y, z) -> 1 - mexp(x)
    g = spherefun(f)
    f = redefine(f)
    @test SampleError(f, g) < tol

    f = (x, y, z) -> mexp(y)
    g = spherefun(f)
    f = redefine(f)
    @test SampleError(f, g) < tol

    f = (x, y, z) -> mexp(z)
    g = spherefun(f)
    f = redefine(f)
    @test SampleError(f, g) < tol

    f = (x, y, z) -> cos(x * y)
    g = spherefun(f)
    f = redefine(f)
    @test SampleError(f, g) < tol

    f = (x, y, z) -> sin(x * y * z)
    g = spherefun(f)
    f = redefine(f)
    @test SampleError(f, g) < tol

    f = (x, y, z) -> sin(x + y * z)
    f = redefine(f)
    g = spherefun(f)
    @test SampleError(f, g) < tol

    f = (x, y, z) -> sin(x + y * z) + 1
    f = redefine(f)
    g = spherefun(f)
    @test SampleError(f, g) < tol

    f = (x, y, z) -> 0 * x
    g = spherefun(f)
    @test norm(g, Inf) == 0

    # Test the vectorize flag is working:
    f = spherefun((x, y, z) -> cos(z))
    g = spherefun((x, y, z) -> cos(z), "vectorize")
    @test norm(f - g) < tol

    f = spherefun((x, y, z) -> x * y * z)
    g = spherefun((x, y, z) -> x * y * z, "vectorize")
    @test norm(f - g) < tol

    f = spherefun((x, y, z) -> 1)
    g = spherefun((x, y, z) -> 1, "vectorize")
    @test norm(f - g) < tol

    # Test construction from samples
    f = spherefun((x, y, z) -> 1 + x * sin(x * y))
    m, n = length(f; nargout = 2)
    F = sample(f, m + mod(m, 2), n)
    g = spherefun(F)
    @test norm(f - g) < tol

    f = spherefun((x, y, z) -> 1 + 0 * x)
    F = ones(2, 2)
    g = spherefun(F)
    @test norm(f - g) < tol

    F = ones(1, 2)
    pass16 = try
        g = spherefun(F)
        false
    catch ME
        ME isa ChebfunError && ME.identifier == "CHEBFUN:SPHEREFUN:constructor:poleSamples"
    end
    @test pass16

    # Test construction from coefficients.
    f = spherefun((x, y, z) -> mexp(-10 * ((x - 1 / sqrt(2))^2 + (z - 1 / sqrt(2))^2 + y^2)))
    C = coeffs2(f)
    g = spherefun(C, "coeffs")
    @test norm(f - g) < tol

    # Test fixed rank construction
    ff = (x, y, z) -> mexp(-10 * ((x - 1 / sqrt(2))^2 + (z - 1 / sqrt(2))^2 + y^2))
    f = spherefun(ff, 5)
    @test rank(f) == 5
    f = spherefun(ff, 6)
    @test rank(f) == 6
    f = spherefun(ff)
    g = spherefun(f, 7)
    @test rank(g) == 7

    # Test zero rank construction gives zero.
    g = spherefun(f, 0)
    @test rank(g) == 0
    @test norm(g) < tol

    pass23 = try
        f = spherefun(ff, -1)
        false
    catch ME
        ME isa ChebfunError && ME.identifier == "CHEBFUN:SPHEREFUN:constructor:parseInputs:domain3"
    end
    @test pass23

    # Check the 'eps' flag works.
    ff = (x, y, z) -> mexp(-10 * ((x - 1 / sqrt(2))^2 + (z - 1 / sqrt(2))^2 + y^2))
    f = spherefun(ff)
    g = spherefun(ff, "eps", 1e-5)
    @test rank(g) < rank(f)
    mf, nf = length(f; nargout = 2)
    mg, ng = length(g; nargout = 2)
    @test (mg < mf) && (ng < nf)

    # Construction from a single value
    f = spherefun(1)
    @test norm(f - 1, Inf) == 0

    # Construction from a string with (x,y,z) variables
    f = spherefun((x, y, z) -> exp(-10 * ((x - 1 / sqrt(2)) .^ 2 + (z - 1 / sqrt(2)) .^ 2 + y .^ 2)))
    g = spherefun("exp(-10*((x-1/sqrt(2)).^2 + (z-1/sqrt(2)).^2 + y.^2))")
    @test norm(f - g, Inf) == 0

    # Construction from a string with (l,t) variables
    f = spherefun((l, t) -> cos(l) .* sin(t))
    g = spherefun("cos(l).*sin(t)")
    @test norm(f - g, Inf) == 0

    pass29 = try
        f = spherefun("x.*y.*z.*w")
        false
    catch ME
        ME isa ChebfunError && ME.identifier == "CHEBFUN:SPHEREFUN:constructor:str2op:depvars"
    end
    @test pass29

    # Construction from zeros matrix should maintain a zeros coefficient
    # matrix.
    f = spherefun(zeros(5, 4))
    n, m = length(f; nargout = 2)
    @test (m == 5) && (n == 4)
end
