# Port of tests/diskfun/test_sample.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
using ChebfunMultivariate: _sa_meshgrid as meshgrid
@testset "diskfun/sample" begin
    tol = 100 * chebfunpref().cheb2Prefs.chebfun2eps
    # Function to test
    f = diskfun((x, y) -> sin(pi * x * y))
    # Ensure the matrix of sampled values is correct.
    m, n = length(f; nargout = 2)
    nn, mm = size(sample(f))
    @test (m == mm) && (n == nn)
    # Sample on fixed grids of various sizes to make sure the right size
    # output is given.
    m = 120
    n = 121
    nn, mm = size(sample(f, m, n))
    @test (m == mm) && (n == nn)
    m = 121
    n = 120
    nn, mm = size(sample(f, m, n))
    @test (m == mm) && (n == nn)
    # Check samples are correct.
    for (m, n) in ((30, 2 * 20 + 1), (31, 2 * 20 + 1), (31, 2 * 20 - 1), (30, 2 * 20 - 1))
        cp = chebpts(n)
        t, r = meshgrid(trigpts(m, [-pi, pi]), cp[div(n + 1, 2):end])
        F = f(t, r, "polar")
        G = sample(f, m, div(n + 1, 2))
        @test norm(vec(F) - vec(G), Inf) < tol
        U, D, V = sample(f, m, div(n + 1, 2); nargout = 3)
        G = U * D * transpose(V)
        @test norm(vec(F) - vec(G), Inf) < tol
    end
    # Sample should return all ones for the function 1.
    f = diskfun((x, y) -> 1 + 0 * x)
    F = sample(f, 128, 128)
    @test norm(vec(F) .- 1, Inf) < tol
    # Check that errors are caught
    try
        F = sample(f, 0, 20)
        @test false
    catch ME
        @test ME isa ChebfunError && ME.identifier == "CHEBFUN:DISKFUN:sample:inputs"
    end
    try
        F = sample(f, 20, 0)
        @test false
    catch ME
        @test ME isa ChebfunError && ME.identifier == "CHEBFUN:DISKFUN:sample:inputs"
    end
end
