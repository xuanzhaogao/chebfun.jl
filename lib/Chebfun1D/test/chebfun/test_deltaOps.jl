# Port of tests/chebfun/test_deltaOps.m
# Test some operations involving chebfuns with delta functions.
using ChebfunCore, Chebfun1D, Test, LinearAlgebra

@testset "chebfun/deltaOps" begin
    pref = chebfunpref()

    tol = pref.deltaPrefs.deltaTol

    # These tests used to live in the scripts in tests/deltafun, but since they
    # create chebfuns, they are better placed here.

    # Some tests for cumsum() based on examples provided by LNT.
    n = 6
    x = chebfun(x -> x, [0, n])
    f = 0.5 * sin(x)
    for j in 1:n-1
        f = f + randn() * dirac(x - j)
    end
    err = norm(diff(cumsum(f)) - f)
    @test err < tol

    x = chebfun(x -> x)
    f = dirac(x - 0.5) + dirac(x) + dirac(x + 0.5) + heaviside(x)
    err = norm(diff(cumsum(f)) - f)
    @test err < tol

    x = chebfun(x -> x)
    f = sign(x) + sign(x - 0.5)
    f2 = f(-1) + cumsum(diff(f))
    err = norm(f - f2)
    @test err < tol

    # A test for diff() based on an example from LNT.
    savedPrefs = chebfunpref()
    chebfunpref_setDefaults(:enableDeltaFunctions, true)
    try
        x = chebfun(x -> x, [0, 5])
        f = 0.5 * sin(x)
        A = randn(4)
        for j in 1:4
            f = f + A[j] * dirac(x - j)
        end
        F = cumsum(0.5 * sin(x))
        for j in 1:4
            F = F + A[j] * heaviside(x - j)
        end
        err = norm(diff(F) - (f - f(0)))
        @test err < tol
    finally
        chebfunpref_setDefaults(savedPrefs)
    end

    # A test involving innerProduct:
    x = chebfun(x -> x)
    @test innerProduct(dirac(x), x) < eps()

    # Test quasi matrix construction
    x = chebfun(x -> x)
    # (MATLAB A = [] (an empty double); horzcat drops empty arguments.)
    A = chebfun()
    A = [A dirac(x - 1)]
    A = [A dirac(x - 0.5)]
    A = [A dirac(x - 0.0)]
    @test (norm(A(:, 2) - dirac(x - 0.5)) < eps()) && (size(A, 2) == 3)
end
