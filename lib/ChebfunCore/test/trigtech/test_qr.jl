# Port of tests/trigtech/test_qr.m
using ChebfunCore, Test, LinearAlgebra, Random
using ChebfunCore: make, techPref, vscale, mnorm

@testset "trigtech/qr" begin
    pref = techPref(TrigTech)

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    # Tests the QR decomposition for a TRIGTECH object F using a grid of points
    # X in [-1  1] for testing samples.
    function test_one_qr(f, x)
        N = size(f, 2)
        Q, R = qr(f; nargout = 2)
        # Check orthogonality.
        ip = innerProduct(Q, Q)
        r1 = maximum(abs.(ip - Matrix(1.0I, N, N))) < 10 * maximum(vscale(f) .* eps())
        # Check that the factorization is accurate.
        err = Q * R - f
        r2 = mnorm(feval(err, x), Inf) < 100 * maximum(vscale(f) .* eps())
        return [r1, r2]
    end

    # Same as the previous function but this time uses the QR factorization
    # with permutations.
    function test_one_qr_with_perm(f, x)
        N = size(f, 2)
        Q, R, E = qr(f; nargout = 3)
        # Check orthogonality.
        ip = innerProduct(Q, Q)
        r1 = maximum(abs.(ip - Matrix(1.0I, N, N))) < 10 * maximum(vscale(f) .* eps())
        # Check that the factorization is accurate.
        err = Q * R - f * E
        r2 = mnorm(feval(err, x), Inf) < 100 * maximum(vscale(f) .* eps())
        return [r1, r2]
    end

    # Do a few spot-checks.
    f = make(TrigTech, x -> exp(sin(pi * x)), nothing, pref)
    @test all(test_one_qr(f, x))
    @test all(test_one_qr_with_perm(f, x))

    f = make(TrigTech, x -> [exp(sin(pi * x)), 3 / (4 - cos(pi * x))], nothing, pref)
    @test all(test_one_qr(f, x))
    @test all(test_one_qr_with_perm(f, x))

    f = make(TrigTech, x -> [1.0, sin(pi * x), cos(pi * x), sin(2 * pi * x), cos(2 * pi * x), sin(3 * pi * x)], nothing, pref)
    @test all(test_one_qr(f, x))
    @test all(test_one_qr_with_perm(f, x))

    f = make(TrigTech, x -> [3 / (4 - exp(im * pi * x)), exp(sin(pi * x)), cos(3 * pi * x)], nothing, pref)
    @test all(test_one_qr(f, x))
    @test all(test_one_qr_with_perm(f, x))

    # Check that the 'vector' flag works properly.
    N = size(f, 2)
    Q1, R1, E1 = qr(f, nothing; nargout = 3)
    Q2, R2, E2 = qr(f, "vector"; nargout = 3)
    err = E1[E2, :] - Matrix(1.0I, N, N)
    @test all(err .== 0)

    # Check a rank-deficient problem. MATLAB R2025a passes the orthogonality
    # check at the original tolerance, which test_qr.m overwrites after #1441.
    f = make(TrigTech, x -> [cos(pi * x), cos(pi * x), cos(pi * x)], nothing, pref)
    Q, R = qr(f, nothing; nargout = 2)
    Q = simplify(Q, 100 * eps())
    @test all(collect(size(Q)) .== 3) && all(collect(size(R)) .== 3)
    @test mnorm(innerProduct(Q, Q) - Matrix(1.0I, 3, 3), Inf) <
          10 * maximum(vscale(f) * eps())

    # Check that the vscale comes out with the correct size for QR of an
    # array-valued chebtech.
    f = make(TrigTech, x -> [sin(pi * x), cos(pi * x), cos(2 * pi * x)], nothing, pref)
    Q, R = qr(f, nothing; nargout = 2)
    @test size(vscale(Q)) == (1, 3)
end
