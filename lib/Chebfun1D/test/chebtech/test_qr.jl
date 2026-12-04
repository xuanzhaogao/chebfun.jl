# Port of tests/chebtech/test_qr.m
# (The 'built-in' method uses legpts/barymat from the toplevel component, the
# 'householder' method abstractQR; checks 21-22 use legpoly and chebfun-level
# qr from the toplevel/chebfun components.)
# NB: as in MATLAB, qr(f, method) passes `method` as the outputFlag, so those
# calls use the default (built-in) method.
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: make, techPref, vscale, feval, innerProduct, mnorm

@testset "chebtech/qr" begin
    pref = techPref(ChebTech2)
    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    # Tests the QR decomposition for a CHEBTECH object F using a grid of points
    # X in [-1  1] for testing samples.
    function test_one_qr(f, x, method)
        N = size(f, 2)
        Q, R = qr(f, method; nargout = 2)
        # Check orthogonality.
        ip = innerProduct(Q, Q)
        r1 = maximum(abs.(ip - Matrix(1.0I, N, N))) < 1e3 * maximum(vscale(f) * eps())
        # Check that the factorization is accurate.
        err = Q * R - f
        r2 = mnorm(feval(err, x), Inf) < 1e3 * maximum(vscale(f) * eps())
        return [r1, r2]
    end

    # Same as the previous function but this time uses the QR factorization
    # with permutations.
    function test_one_qr_with_perm(f, x, method)
        N = size(f, 2)
        Q, R, E = qr(f, method; nargout = 3)
        # Check orthogonality.
        ip = innerProduct(Q, Q)
        r1 = maximum(abs.(ip - Matrix(1.0I, N, N))) < 1e3 * maximum(vscale(f) * eps())
        # Check that the factorization is accurate.
        err = Q * R - f * E
        r2 = mnorm(feval(err, x), Inf) < 1e3 * maximum(vscale(f) * eps())
        return [r1, r2]
    end

    f = nothing
    for (testclass, method) in ((ChebTech1, "householder"), (ChebTech1, "built-in"),
                                (ChebTech2, "householder"), (ChebTech2, "built-in"))
        # Do a few spot-checks.

        f = make(testclass, x -> sin(x), nothing, pref)
        @test all(test_one_qr(f, x, method))
        @test all(test_one_qr_with_perm(f, x, method))

        f = make(testclass, x -> [cos(x), exp(x)], nothing, pref)
        @test all(test_one_qr(f, x, method))
        @test all(test_one_qr_with_perm(f, x, method))

        f = make(testclass, x -> [1.0, x, x^2, x^3, x^4, x^5, x^6, x^7], nothing, pref)
        @test all(test_one_qr(f, x, method))
        @test all(test_one_qr_with_perm(f, x, method))

        f = make(testclass, x -> [1 / (1 + im * x^2), sinh((1 - im) * x), exp(x) - x^3],
                 nothing, pref)
        @test all(test_one_qr(f, x, method))
        @test all(test_one_qr_with_perm(f, x, method))

        # Check that the 'vector' flag works properly.
        N = size(f, 2)
        Q1, R1, E1 = qr(f, nothing, method; nargout = 3)
        Q2, R2, E2 = qr(f, "vector", method; nargout = 3)
        err = E1[:, E2] - Matrix(1.0I, N, N)
        @test all(vec(err) .== 0)

        # Check a rank-deficient problem:
        f = make(testclass, x -> [x, x, x], nothing, pref)
        Q, R = qr(f, nothing, method; nargout = 2)
        @test all(size(Q) .== 3) && all(size(R) .== 3)

        # Check that the vscale comes out with the correct size for QR of an
        # array-valued chebtech.
        f = make(testclass, x -> [x, x^2, x^3], nothing, pref)
        Q, R = qr(f, nothing, method; nargout = 2)
        @test size(vscale(Q)) == (1, 3)
    end

    # These use legpoly (toplevel) and chebfun qr (chebfun component):
    @testset "legpoly (chebfun-level)" begin
        n = 4999
        L = legpoly(collect(n:n+1))
        Q, R = qr(L; nargout = 2)
        @test norm(Q * diagm(sqrt.(1 ./ ((n:n+1) .+ 0.5))) - L) <
              5e4 * maximum(vscale(f) * eps())
        n = 10000
        L = legpoly(collect(n:n+5))
        Q, R = qr(L; nargout = 2)
        @test norm(Q * diagm(sqrt.(1 ./ ((n:n+5) .+ 0.5))) - L) <
              5e4 * maximum(vscale(f) * eps())
    end
end
