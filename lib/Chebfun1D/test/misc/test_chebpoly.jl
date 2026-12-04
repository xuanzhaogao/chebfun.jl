# Port of tests/misc/test_chebpoly.m
# (The MATLAB row vector n of degrees is a 1 x 6 Matrix here.)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra
using ChebfunCore: linspace

@testset "misc/chebpoly" begin
    tol = 1e-14

    n = [0 1 2 3 5 8]           # Test degrees.
    x = linspace(-1, 1, 10)     # Test points.
    x = x[[2, end - 1]]         # Ignore +/-1 for convenience.

    # First kind;
    T1 = chebpoly(n, 1)
    T1x = feval(T1, x)
    T2 = cos.(acos.(x) * n)
    err = T2 - T1x
    @test norm(vec(err), Inf) < tol

    # Second kind;
    U1 = chebpoly(n, 2)
    U1x = feval(U1, x)
    U2 = sin.(acos.(x) * (n .+ 1)) ./ sin.(acos.(x) * (1 .+ 0 .* n))
    err = U2 - U1x
    @test norm(vec(err), Inf) < tol

    # Check a couple of mins and maxes
    T = chebpoly(27)
    @test abs(maximum(T) - 1) < tol

    # Check a couple of mins and maxes
    T = chebpoly(44)
    @test abs(minimum(T) + 1) < tol

    # And a little quasimatrix
    T = chebpoly(7:8)
    @test begin
        v = T * [1, 1]
        abs(v(-1)) < tol
    end

    # Make sure big degrees work
    T = chebpoly(1e5)
    @test abs(T(1) - 1) < tol
end
