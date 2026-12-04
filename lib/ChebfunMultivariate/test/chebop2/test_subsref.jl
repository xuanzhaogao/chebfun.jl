# Port of tests/chebop2/test_subsref.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: mnorm
@testset "chebop2/subsref" begin
    # Test CHEBOP2 SUBSREF
    N = chebop2(u -> diff(u, 2, 1) + diff(u, 2, 2))

    @test (size(N(10, 10), 1) - 100) == 0
    @test (size(N(10, 10), 2) - 100) == 0

    m = 5; n = 10
    @test (size(N(m, n), 1) - m * n) == 0
    @test (size(N(m, n), 2) - m * n) == 0

    m = 5; n = 10
    @test (size(N(m), 1) - m^2) == 0
    @test mnorm(N(n, n) - N(n)) == 0

    # GET a property:
    @test mnorm(N.coeffs - [0 0 1; 0 0 0; 1 0 0]) == 0

    # Test mtimes for variable coefficient PDOs:
    f = chebfun2((x, y) -> real(exp(x + im * y)))
    N = chebop2((x, y, u) -> diff(u, 2, 1) + diff(u, 2, 2))
    N.lbc = f(-1, :); N.rbc = f(1, :)
    N.ubc = f(:, 1); N.dbc = f(:, -1)
    @test norm(N(f)) < 1e-11

    #
    N = chebop2((x, y, u) -> laplacian(u))
    N.lbc = f(-1, :); N.rbc = f(1, :)
    N.ubc = f(:, 1); N.dbc = f(:, -1)
    @test norm(N * f) < 1e-11
end
