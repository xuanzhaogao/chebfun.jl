# Port of tests/chebop2/test_basicArithmetic.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
@testset "chebop2/basicArithmetic" begin
    # Check that we can do the basic arithmetic on chebop2 objects.
    pref = chebfunpref()
    tol = 10 * pref.cheb2Prefs.chebfun2eps

    function coefferr(ERROR)
        err = 0.0
        C = ERROR.coeffs
        for jj in 1:size(C, 1)
            for kk in 1:size(C, 2)
                err = err + norm(C[jj, kk])
            end
        end
        return err
    end

    N1 = chebop2((x, y, u) -> diff(u, 2, 2))
    N2 = chebop2((x, y, u) -> x .* diff(u, 2, 1))
    N = N1 + N2

    EXACT = chebop2((x, y, u) -> diff(u, 2, 2) + x .* diff(u, 2, 1))
    ERROR = N - EXACT
    @test abs(coefferr(ERROR)) < tol

    N1 = chebop2(u -> diff(u, 2, 2))
    N2 = chebop2((x, y, u) -> x .* diff(u, 2, 1))
    N = N1 + N2

    EXACT = chebop2((x, y, u) -> diff(u, 2, 2) + x .* diff(u, 2, 1))
    ERROR = N - EXACT
    @test abs(coefferr(ERROR)) < tol

    N1 = chebop2((x, y, u) -> y .* diff(u, 2, 2))
    N2 = chebop2(u -> diff(u, 2, 1))
    N = N1 + N2

    EXACT = chebop2((x, y, u) -> y .* diff(u, 2, 2) + diff(u, 2, 1))
    ERROR = N - EXACT
    @test abs(coefferr(ERROR)) < tol
end
