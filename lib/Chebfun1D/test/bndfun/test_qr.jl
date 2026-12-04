# Port of tests/bndfun/test_qr.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct, feval, innerProduct, mnorm
using Base: get

@testset "bndfun/qr" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))

    # Tests the QR decomposition for a BNDFUN object F using a grid of points
    # X in [-1  1] for testing samples.
    test_one_qr = function (f, x)
        local N, Q, R, E, ip, r1, r2, err
        N = size(f, 2)
        Q, R = qr(f; nargout = 2)

        # Check orthogonality.
        ip = innerProduct(Q, Q)
        r1 = maximum(abs.(ip - Matrix(I, N, N))) < 10 * vsm(f) * eps()

        # Check that the factorization is accurate.
        err = Q * R - f
        r2 = mnorm(feval(err, x), Inf) < 1e2 * vsm(f) * eps()
        return [r1, r2]
    end

    # Same as the previous function but this time uses the QR factorization
    # with permutations.
    test_one_qr_with_perm = function (f, x)
        local N, Q, R, E, ip, r1, r2, err
        N = size(f, 2)
        Q, R, E = qr(f; nargout = 3)

        # Check orthogonality.
        ip = innerProduct(Q, Q)
        r1 = maximum(abs.(ip - Matrix(I, N, N))) < 10 * vsm(f) * eps()

        # Check that the factorization is accurate.
        err = Q * R - f * E
        r2 = mnorm(feval(err, x), Inf) < 1e2 * vsm(f) * eps()
        return [r1, r2]
    end

    # Set the domain
    dom = [-2.0, 7.0]

    # Create seed for random number generator
    Random.seed!(6178)

    # Generate a few random points to use as test values.
    x = (dom[2] - dom[1]) .* rand(100) .+ dom[1]

    # Do a few spot-checks.

    f = bndfun(x -> sin(x), MStruct(domain = dom), pref)
    @test all(test_one_qr(f, x))
    @test all(test_one_qr_with_perm(f, x))

    f = bndfun(x -> [cos(x), exp(x)], MStruct(domain = dom), pref)
    @test all(test_one_qr(f, x))
    @test all(test_one_qr_with_perm(f, x))

    f = bndfun(x -> [1.0, x, x^2, x^3, x^4, x^5, x^6, x^7], MStruct(domain = dom), pref)
    @test all(test_one_qr(f, x))
    @test all(test_one_qr_with_perm(f, x))

    f = bndfun(x -> [1 / (1 + im * x^2), sinh((1 - im) * x), (exp(x) - x^3)],
               MStruct(domain = dom), pref)
    @test all(test_one_qr(f, x))
    @test all(test_one_qr_with_perm(f, x))

    # Check that the 'vector' flag works properly.
    N = size(f, 2)
    Q1, R1, E1 = qr(f; nargout = 3)
    Q2, R2, E2 = qr(f, "vector"; nargout = 3)
    err = E1[:, E2] - Matrix(I, N, N)
    @test all(err .== 0)

    # Check a rank-deficient problem:
    f = bndfun(x -> [x, x, x], MStruct(domain = dom), pref)
    Q, R = qr(f; nargout = 2)
    @test all(collect(size(Q)) .== 3) && all(collect(size(R)) .== 3)
    I3 = Matrix(1.0I, 3, 3)
    @test mnorm(innerProduct(Q, Q) - I3, Inf) < vsm(f) * eps()
end
