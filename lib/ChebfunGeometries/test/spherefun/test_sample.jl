# Port of tests/spherefun/test_sample.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
using ChebfunCore: linspace, ChebfunError
using ChebfunMultivariate: _sa_meshgrid as meshgrid
@testset "spherefun/sample" begin
    tol = 100 * chebfunpref().cheb2Prefs.chebfun2eps

    f = spherefun((x, y, z) -> sin(pi * x * y))
    m, n = length(f; nargout = 2)
    nn, mm = size(sample(f))
    @test (m == mm) && (n == nn)

    m = 120
    n = 121
    nn, mm = size(sample(f, m, n))
    @test (m == mm) && (n == nn)

    m = 121
    n = 120
    nn, mm = size(sample(f, m, n))
    @test (m == mm) && (n == nn)

    # Compare sample with evaluation for even/odd numbers of points:
    for (m, n) in ((30, 20), (30, 21), (31, 20), (31, 21))
        lam, th = meshgrid(trigpts(m, [-pi, pi]), linspace(0, pi, n))
        F = f(lam, th)
        G = sample(f, m, n)
        @test norm(vec(F) - vec(G), Inf) < tol
        U, D, V = sample(f, m, n; nargout = 3)
        G = U * D * transpose(V)
        @test norm(vec(F) - vec(G), Inf) < tol
    end

    f = spherefun((x, y, z) -> 1 + 0 * x)
    F = sample(f, 128, 128)
    @test norm(vec(F) .- 1, Inf) < tol

    pass13 = try
        F = sample(f, 0, 20)
        false
    catch ME
        ME isa ChebfunError && ME.identifier == "CHEBFUN:SPHEREFUN:sample:inputs"
    end
    @test pass13

    pass14 = try
        F = sample(f, 20, 0)
        false
    catch ME
        ME isa ChebfunError && ME.identifier == "CHEBFUN:SPHEREFUN:sample:inputs"
    end
    @test pass14
end
