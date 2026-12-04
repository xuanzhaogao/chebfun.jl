# Port of tests/diskfunv/test_constructor.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
using ChebfunMultivariate: _sa_meshgrid as meshgrid
@testset "diskfunv/constructor" begin
    # Get tolerance:
    tol = 2e3 * chebfunpref().cheb2Prefs.chebfun2eps
    getPoints = function (m, n)
        x = trigpts(2 * n, [-pi, pi])
        y = chebpts(m)
        y = y[ceil(Int, m / 2):end]
        return x, y
    end
    SampleError = function (h, u, v)
        m = 13
        n = m
        x, y = getPoints(m, n)
        t, r = meshgrid(x, y)
        H = h(vec(t), vec(r), "polar")
        U = vcat(permutedims(u.(vec(t), vec(r))), permutedims(v.(vec(t), vec(r))))
        return norm(vec(H) - vec(U), Inf)
    end
    # Wrap Cartesian f so it can be evaluated in polar coordinates
    redefine_function_handle = f -> ((th, r) -> diskfun_pol2cartf(f, th, r))

    u = redefine_function_handle((x, y) -> x^2 + y^2)
    v = u
    f = diskfunv(u, v, "polar")
    @test SampleError(f, u, v) < tol
    # try Cartesian
    u2 = (x, y) -> x^2 + y^2
    f = diskfunv(u2, u2)
    @test SampleError(f, u, v) < tol

    u = redefine_function_handle((x, y) -> exp(-cos(pi * (x + y))))
    v = redefine_function_handle((x, y) -> x * sin(x * y))
    f = diskfunv(u, v, "polar")
    @test SampleError(f, u, v) < tol

    u = redefine_function_handle((x, y) -> x * y)
    uv = redefine_function_handle((x, y) -> x * y)
    f = diskfunv(u, u)
    g = diskfunv(uv, uv, "vectorize")
    @test norm(f - g) < tol
    # vectorize and polar
    u = (t, r) -> r * cos(t)
    uv = (t, r) -> r * cos(t)
    f = diskfunv(u, u, "polar")
    g = diskfunv(uv, uv, "vectorize", "polar")
    @test norm(f - g) < tol

    # Test errors
    u = (x, y) -> x
    try
        g = diskfunv(u)
        @test false
    catch ME
        @test ME isa ChebfunError && ME.identifier == "CHEBFUN:DISKFUNV:diskfunv:arrayValued"
    end
    try
        g = diskfunv(u, u, u)
        @test false
    catch ME
        @test ME isa ChebfunError && ME.identifier == "CHEBFUN:DISKFUNV:diskfunv:arrayValued"
    end
    try
        g = diskfunv(u, "polar")
        @test false
    catch ME
        @test ME isa ChebfunError && ME.identifier == "CHEBFUN:DISKFUNV:diskfunv:arrayValued"
    end
end
