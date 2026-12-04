# Port of tests/diskfun/test_constructor.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
using ChebfunMultivariate: _sa_meshgrid as meshgrid
@testset "diskfun/constructor" begin
    # Get tolerance:
    tol = 2e3 * chebfunpref().cheb2Prefs.chebfun2eps
    getPoints = function (m, n)
        x = trigpts(2 * n, [-pi, pi])
        y = chebpts(m)
        y = y[ceil(Int, m / 2):end]
        return x, y
    end
    SampleError = function (h, g)
        m = 7
        n = m - 1
        x, y = getPoints(m, n)
        L2, T2 = meshgrid(x, y)
        F = h.(L2, T2)
        approx = fevalm(g, x, y)
        return norm(vec(F) - vec(approx), Inf)
    end
    # Wrap Cartesian f so it can be evaluated in polar coordinates
    redefine_function_handle = f -> ((th, r) -> diskfun_pol2cartf(f, th, r))

    f = (t, r) -> (r * cos(t))^2 + (r * sin(t))^2
    g = diskfun(f, "polar")
    @test SampleError(f, g) < tol
    f = (x, y) -> exp(-cos(pi * (x + y)))
    g = diskfun(f)
    f = redefine_function_handle(f)
    @test SampleError(f, g) < tol
    f = (t, r) -> cos(pi * r * cos(t)) + sin(5 * (r * sin(t))) - 1
    g = diskfun(f, "polar")
    @test SampleError(f, g) < tol
    f = (x, y) -> exp(y) # is it ok to throw in 'cart', even though not needed?
    g = diskfun(f, "cart")
    f = redefine_function_handle(f)
    @test SampleError(f, g) < tol
    f = (x, y) -> 1 - exp(x)
    g = diskfun(f)
    f = redefine_function_handle(f)
    @test SampleError(f, g) < tol
    f = (x, y) -> exp(-x) + exp(-y)
    g = diskfun(f)
    f = redefine_function_handle(f)
    @test SampleError(f, g) < tol
    f = (x, y) -> cos(2 * x * y)
    g = diskfun(f)
    f = redefine_function_handle(f)
    @test SampleError(f, g) < tol
    f = (x, y) -> sin(x * y)
    g = diskfun(f)
    f = redefine_function_handle(f)
    @test SampleError(f, g) < tol
    f = (x, y) -> sin(11 * pi * x) - sin(3 * pi * x) + sin(y)
    g = diskfun(f)
    f = redefine_function_handle(f)
    @test SampleError(f, g) < tol
    f = (x, y) -> sech(cos(9 * y) + sin(7 * (x - 1))) # rank 102
    g = diskfun(f)
    f = redefine_function_handle(f)
    @test SampleError(f, g) < 2e1 * tol

    f = (x, y) -> 0 * x
    g = diskfun(f)
    h = diskfun(f, "polar")
    @test norm(g, Inf) == 0
    @test norm(h, Inf) == 0

    # Test the vectorize flag is working:
    f = diskfun((x, y) -> cos(x))
    g = diskfun((x, y) -> cos(x), "vectorize")
    @test norm(f - g) < tol
    f = diskfun((t, r) -> r * sin(t), "polar")
    g = diskfun((t, r) -> r * sin(t), "polar", "vectorize")
    @test norm(f - g) < tol
    f = diskfun((x, y) -> x * y)
    g = diskfun((x, y) -> x * y, "vectorize")
    @test norm(f - g) < tol
    f = diskfun((x, y) -> 1)
    g = diskfun((x, y) -> 1, "vectorize")
    @test norm(f - g) < tol

    # Test construction from samples
    f = diskfun((x, y) -> 1 + x * sin((x - 0.5) * y))
    m, n = length(f; nargout = 2)
    F = sample(f, m + mod(m, 2), n)
    g = diskfun(F)
    @test norm(f - g) < tol
    f = diskfun((x, y) -> 1 + 0 * x)
    F = ones(1, 1)
    g = diskfun(F)
    @test norm(f - g) < tol

    # Test construction from coefficients.
    f = diskfun((x, y) -> exp(-10 * ((x - 0.1)^2 + y^2)))
    C = coeffs2(f)
    g = diskfun(C, "coeffs")
    @test norm(f - g) < tol

    # Test fixed rank construction
    ff = (x, y) -> exp(-10 * ((x - 0.1)^2 + y^2))
    f = diskfun(ff, 5)
    @test rank(f) == 5
    f = diskfun(ff, 6)
    @test rank(f) == 6
    f = diskfun(ff)
    g = diskfun(f, 7)
    @test rank(g) == 7
    ff = (t, r) -> exp(-10 * ((r * cos(t) - 0.1)^2 + (r * sin(t))^2))  # polar
    f = diskfun(ff, 5, "polar")
    @test rank(f) == 5

    # Test zero rank construction gives zero.
    g = diskfun(f, 0)
    @test rank(g) == 0
    @test norm(g) < tol

    try
        f = diskfun(ff, -1)
        @test false
    catch ME
        @test ME isa ChebfunError && ME.identifier == "CHEBFUN:DISKFUN:constructor:parseInputs:domain3"
    end

    # Check the 'eps' flag works.
    ff = (x, y) -> exp(-10 * ((x - 0.1)^2 + y^2))
    f = diskfun(ff)
    g = diskfun(ff, "eps", 1e-5)
    @test rank(g) < rank(f)
    mf, nf = length(f; nargout = 2)
    mg, ng = length(g; nargout = 2)
    @test (mg < mf) && (ng < nf)

    # Construction from a single value
    f = diskfun(1)
    @test norm(f - 1, Inf) == 0

    # Construction from a string with (x,y) variables
    f = diskfun((x, y) -> exp(-10 * ((x - 0.1)^2 + y^2)))
    g = diskfun("exp(-10*((x-.1).^2  + y.^2))")
    @test norm(f - g, Inf) == 0

    # Construction from a string with (t,r) variables
    f = diskfun((t, r) -> r * cos(t), "polar")
    g = diskfun("y.*cos(x)", "polar") # alphabetic order; can't use r and t
    @test norm(f - g, Inf) == 0

    try
        f = diskfun("x.*y.*z")
        @test false
    catch ME
        @test ME isa ChebfunError && ME.identifier == "CHEBFUN:DISKFUN:constructor:str2op:depvars"
    end

    # Construction from zeros matrix should maintain a zeros coefficient
    # matrix.
    f = diskfun(zeros(5, 4))
    n, m = length(f; nargout = 2)
    @test (m == 5) && (n == 4)

    # Fixed length test.
    m = 24; n = 10
    f = diskfun((x, y) -> exp(-10 * ((x - 0.5 / sqrt(2))^2 + (y - 0.5 / sqrt(2))^2)), [m n])
    nf, mf = length(f; nargout = 2)
    @test (mf == m + 1) && (nf == 2 * n)
end
