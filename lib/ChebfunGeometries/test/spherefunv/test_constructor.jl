# Port of tests/spherefunv/test_constructor.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
using ChebfunCore: ChebfunError, linspace
@testset "spherefunv/constructor" begin
    # Test the spherefunv constructor

    # Get tolerance:
    tol = 2e3 * chebfunpref().cheb2Prefs.chebfun2eps

    # nargin(f) = 2, then we are already on the sphere, if nargin(f) = 3,
    # then do change of variables (all functions here have three arguments):
    # wrap f so it can be evaluated in spherical coordinates.
    redefine_function_handle(f) = (lam, th) -> spherefun_sphf2cartf(f, lam, th, 0)

    function SampleError(h, u, v, w)
        m = 13
        n = m
        x = trigpts(2 * n, [-pi, pi])
        y = linspace(0, pi, m)
        L2 = [x[j] for i in 1:m, j in 1:2*n]     # meshgrid(x, y)
        T2 = [y[i] for i in 1:m, j in 1:2*n]
        H = h(vec(L2), vec(T2))
        U = [permutedims(u.(vec(L2), vec(T2)));
             permutedims(v.(vec(L2), vec(T2)));
             permutedims(w.(vec(L2), vec(T2)))]
        return norm(vec(H) - vec(U), Inf)
    end

    u = redefine_function_handle((x, y, z) -> x^2 + y^2 + z^2)
    v = u
    w = u
    f = spherefunv(u, v, w)
    @test SampleError(f, u, v, w) < tol

    u = redefine_function_handle((x, y, z) -> exp(-cos(pi * (x + y + z))))
    v = redefine_function_handle((x, y, z) -> x * sin(x * y))
    w = redefine_function_handle((x, y, z) -> 1 + exp(x * cos(x * y)))
    f = spherefunv(u, v, w)
    @test SampleError(f, u, v, w) < tol

    u = redefine_function_handle((x, y, z) -> x * y * z)
    uv = redefine_function_handle((x, y, z) -> x * y * z)
    f = spherefunv(u, u, u)
    g = spherefunv(uv, uv, uv, "vectorize")
    @test norm(f - g) < tol

    # Test errors
    u = (x, y, z) -> x
    err = try
        spherefunv(u)
        nothing
    catch ME
        ME
    end
    @test err isa ChebfunError && err.identifier == "CHEBFUN:SPHEREFUNV:spherefunv:arrayValued"

    err = try
        spherefunv(u, u)
        nothing
    catch ME
        ME
    end
    @test err isa ChebfunError && err.identifier == "CHEBFUN:SPHEREFUNV:spherefunv:arrayValued"

    err = try
        spherefunv(u, u, u, u)
        nothing
    catch ME
        ME
    end
    @test err isa ChebfunError && err.identifier == "CHEBFUN:SPHEREFUNV:spherefunv:arrayValued"
end
