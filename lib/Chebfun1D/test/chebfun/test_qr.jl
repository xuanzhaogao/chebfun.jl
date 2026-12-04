# Port of tests/chebfun/test_qr.m
# Test QR factorization of Chebfun quasimatrices.
using ChebfunCore, Chebfun1D, Test, LinearAlgebra
using Chebfun1D: cheb2quasi
using ChebfunCore: normest

@testset "chebfun/qr" begin
    pref = chebfunpref()

    ## Test a smooth CHEBFUN:
    A = chebfun(x -> [x, 1im * x, 1 + 0 * x, 1 + 1im + 0 * x, (2 - 1im) * x], [0, 1], pref)
    @test rank(A) == 2
    Q, R = qr(A; nargout = 2)

    tol = eps()
    # Test 2 confirms that the columns of Q are orthonormal:
    @test abs(cond(Q) - 1) < 1e-13 * (tol / eps())

    # Test 3 confirms that the Q and R factors have the right product.
    @test norm(A - Q * R) < 1e-13 * (tol / eps())

    # Test a QR of a quasimatrix:
    Aq = cheb2quasi(A)
    Q2, R2 = qr(Aq; nargout = 2)
    @test normest(Q - Q2) + opnorm(R - R2) < 1e-13 * (tol / eps())

    ## Test with a breakpoint:
    A[0.5, :] = feval(A, 0.5)
    @test rank(A) == 2
    Q, R = qr(A; nargout = 2)

    tol = eps()
    # Test 2 confirms that the columns of Q are orthonormal:
    @test abs(cond(Q) - 1) < 1e-13 * (tol / eps())

    # Test 3 confirms that the Q and R factors have the right product.
    @test norm(A - Q * R) < 1e-13 * (tol / eps())

    Aq[0.5, 1] = A(0.5, 1)
    Q2, R2 = qr(Aq; nargout = 2)
    @test normest(Q - Q2) + opnorm(R - R2) < 1e-13 * (tol / eps())

    ## Check for bug in piecewise QR from commit 9ba78c2a.
    f = chebfun(x -> [sin(x), cos(x), exp(x)], [-1, 0, 1], pref)
    Q, R = qr(f; nargout = 2)
    @test norm(f - Q * R) < 10 * vscale(f) * eps()

    Q2, R2 = qr(cheb2quasi(f); nargout = 2)
    @test normest(Q - Q2) + opnorm(R - R2) < 1e-13 * (tol / eps())

    # Check QR of a CHEBFUN with one column and breakpoints.
    f = chebfun(x -> 1 + 0 * x, [-1, 0, 1], pref)
    Q, R = qr(f; nargout = 2)
    @test norm(f - Q * R) < 10 * vscale(f) * eps() &&
          abs(first(Q' * Q) - 1) < 10 * vscale(Q) * eps()
    Q2, R2 = qr(cheb2quasi(f); nargout = 2)
    @test normest(Q - Q2) + opnorm(R - R2) < 1e-13 * (tol / eps())

    ## Check QR of a CHEBFUN based on CHEBTECH1.
    # (The MATLAB test repeats this block twice verbatim.)
    p = chebfunpref(pref)
    p.tech = ChebTech1
    f = chebfun(x -> [sin(x), cos(x), exp(x)], [-1, 0, 1], p)
    Q, R = qr(f; nargout = 2)
    @test f.funs[1].onefun isa ChebTech1 &&
          norm(f - Q * R) < 10 * vscale(f) * eps() &&
          norm(Q' * Q - I) < 10 * vscale(Q) * eps()
    Q2, R2 = qr(cheb2quasi(f); nargout = 2)
    @test normest(Q - Q2) + opnorm(R - R2) < 1e-13 * (tol / eps())

    ## Test QR of a zero chebfun
    Q, R = qr(chebfun(0, [0, 3]); nargout = 2)
    @test all(R .== 0) && abs(first(Q' * Q) - 1) < 1e-13 * (tol / eps())
end
