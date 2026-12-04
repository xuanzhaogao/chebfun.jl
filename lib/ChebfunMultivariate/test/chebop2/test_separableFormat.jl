# Port of tests/chebop2/test_separableFormat.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: mnorm
@testset "chebop2/separableFormat" begin
    # Test code for computing separable format of PDOs.

    # CheckCoeffs  debugging script.
    function checkCoeffs(A, cellU, S, cellV)
        err = zeros(size(cellU, 1), size(cellV, 1))
        for jj in 1:size(cellU, 1)
            for kk in 1:size(cellV, 1)
                a = cellU[jj, 1] * S[1, 1] * transpose(cellV[kk, 1])
                for r in 2:size(cellU, 2)
                    a = a + cellU[jj, r] * S[r, r] * transpose(cellV[kk, r])
                end
                err[jj, kk] = norm(a - A[jj, kk])
            end
        end
        return mnorm(err) < 1e-8
    end

    # Constant coefficient, Laplace:
    N = chebop2((x, y, u) -> diff(u, 2, 1) + diff(u, 2, 2), [-1, 1, -1, 1])
    U, S, V = chebop2_separableFormat(N)
    @test checkCoeffs(N.coeffs, U, S, V)

    # Constant coefficient, helmholtz:
    N = chebop2((x, y, u) -> diff(u, 2, 1) + diff(u, 2, 2) + 100 * u, [-1, 1, -1, 1])
    U, S, V = chebop2_separableFormat(N)
    @test checkCoeffs(N.coeffs, U, S, V)

    # Rank 3 PDO:
    N = chebop2((x, y, u) -> diff(u, 2, 1) + diff(u, 2, 2) + (10 * x + y) .* u, [-1, 1, -1, 1])
    U, S, V = chebop2_separableFormat(N)
    @test checkCoeffs(N.coeffs, U, S, V)

    # Highly oscillatory variable coefficient:
    N = chebop2((x, y, u) -> diff(u, 2, 1) + diff(u, 2, 2) + cos(100 * x) .* u, [-1, 1, -1, 1])
    U, S, V = chebop2_separableFormat(N)
    @test checkCoeffs(N.coeffs, U, S, V)

    # Helmholtz with gravity:
    N = chebop2((x, y, u) -> diff(u, 2, 1) + diff(u, 2, 2) + (10 + y) .* u, [-1, 1, -1, 1])
    U, S, V = chebop2_separableFormat(N)
    @test checkCoeffs(N.coeffs, U, S, V)

    # On non-standard domain:
    N = chebop2((x, y, u) -> diff(u, 2, 1) + diff(u, 2, 2) + (10 + y) .* u,
                [-1, pi / 3, -sqrt(3) / 2, 1.1])
    U, S, V = chebop2_separableFormat(N)
    @test checkCoeffs(N.coeffs, U, S, V)

    # Variable coefficients on higher derivatives:
    N = chebop2((x, y, u) -> (1 + x .^ 2) .* diff(u, 2, 1) + diff(u, 2, 2) + u,
                [-1, pi / 3, -sqrt(3) / 2, 1.1])
    U, S, V = chebop2_separableFormat(N)
    @test checkCoeffs(N.coeffs, U, S, V)

    # Heat equation:
    N = chebop2((x, y, u) -> diff(u, 1, 1) - diff(u, 2, 2), [-1, 1, 0, 10])
    U, S, V = chebop2_separableFormat(N)
    @test checkCoeffs(N.coeffs, U, S, V)

    # Wave equation:
    N = chebop2((x, y, u) -> diff(u, 1, 2) - x .^ 2 .* diff(u, 2, 2) + y .* u, [-1, 1, 0, 10])
    U, S, V = chebop2_separableFormat(N)
    @test checkCoeffs(N.coeffs, U, S, V)

    # complex scalar:
    N = chebop2((x, y, u) -> im * diff(u, 1, 1))
    U, S, V = chebop2_separableFormat(N)
    @test checkCoeffs(N.coeffs, U, S, V)

    # Complex heat equation?
    N = chebop2((x, y, u) -> im * diff(u, 1, 1) + (1 + im) * diff(u, 1, 2))
    U, S, V = chebop2_separableFormat(N)
    @test checkCoeffs(N.coeffs, U, S, V)

    # Time-independent Schrodinger (complex coefficients):
    hb = 0.0256
    N = chebop2((x, y, u) -> im * hb * diff(u, 1, 1) + hb^2 * diff(u, 2, 2) - x .^ 2 .* u,
                [-1, 1, 0, 10])
    U, S, V = chebop2_separableFormat(N)
    @test checkCoeffs(N.coeffs, U, S, V)
end
