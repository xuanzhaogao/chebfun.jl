# Port of tests/misc/test_legpoly.m
# MATLAB's legendre(n, x) (row 1 = the Legendre polynomial P_n) is replaced by
# the three-term recurrence evaluated in 256-bit BigFloat arithmetic.  MATLAB
# norm(A) of a matrix (2-norm) is opnorm(A).  The MATLAB column vector
# [1;2;...;10] is a 10 x 1 Matrix.
using Chebfun, Test, LinearAlgebra
using Chebfun: linspace

@testset "misc/legpoly" begin
    pref = chebfunpref()

    # P_n(x) at the points xx (MATLAB: P = legendre(n, xx); P(1, :)).
    function legendre0(n, xx)
        return map(xx) do x
            setprecision(BigFloat, 256) do
                xb = big(x)
                p0, p1 = one(xb), xb
                n == 0 && return Float64(p0)
                for k in 2:n
                    p0, p1 = p1, ((2k - 1) * xb * p1 - (k - 1) * p0) / k
                end
                return Float64(p1)
            end
        end
    end

    ## Test method 1 on [-1 1]:

    # Test 1 confirms that the elements of the array-valued chebfun p
    # are Legendre polynomials:
    p = legpoly(900:1100, [-1, 1], 0, 1)
    xx = linspace(-1, 1, 10)
    P = legendre0(900, xx)
    # needs core: column extraction p[:, 1] (MATLAB p(:,1)); struct: scalar vscale
    @test_broken begin
        err = norm(feval(p[:, 1], xx) - P, Inf)
        tol = 5e3 * eps() * vscale(p)
        err < tol
    end

    # Test 2 confirms orthogonality:
    # needs struct: adjoint (MATLAB p'), scalar vscale; arith: mtimes/conj
    @test_broken begin
        err = opnorm(p' * p - diagm(diag(p' * p)))
        tol = 5e1 * eps() * vscale(p)
        err < tol
    end

    # Test 3 confirms othonormality:
    p = legpoly(900:1100, [-1, 1], "normalize", 1)
    # needs struct: adjoint (MATLAB p'), scalar vscale; arith: mtimes/conj
    @test_broken begin
        err = opnorm(p' * p - I(201))
        tol = 5e3 * eps() * vscale(p)
        err < tol
    end

    ## Test method 1 on [-1 1] (no domain passed):

    # Test 4 confirms that the elements of the array-valued chebfun p
    # are Legendre polynomials:
    p = legpoly(900:1100, [-1, 1], 0, 1)
    xx = linspace(-1, 1, 10)
    P = legendre0(900, xx)
    # needs core: column extraction p[:, 1] (MATLAB p(:,1)); struct: scalar vscale
    @test_broken begin
        err = norm(feval(p[:, 1], xx) - P, Inf)
        tol = 5e3 * eps() * vscale(p)
        err < tol
    end

    # Test 5 confirms orthogonality:
    # needs struct: adjoint (MATLAB p'), scalar vscale; arith: mtimes/conj
    @test_broken begin
        err = opnorm(p' * p - diagm(diag(p' * p)))
        tol = 5e1 * eps() * vscale(p)
        err < tol
    end

    # Test 6 confirms othonormality:
    p = legpoly(900:1100, "normalize", 1)
    # needs struct: adjoint (MATLAB p'), scalar vscale; arith: mtimes/conj
    @test_broken begin
        err = opnorm(p' * p - I(201))
        tol = 5e3 * eps() * vscale(p)
        err < tol
    end

    ## Test method 1 on [0 10000]:

    # Test 7 confirms orthogonality:
    p = legpoly(900:1100, [0, 10000], "normalize", 1)
    # needs struct: adjoint (MATLAB p'), scalar vscale; arith: mtimes/conj
    @test_broken begin
        err = opnorm(p' * p - diagm(diag(p' * p)))
        tol = 1e5 * eps() * vscale(p)
        err < tol
    end

    # Test 8 confirms othonormality:
    p = legpoly(900:1100, [0, 10000], "normalize", 1)
    # needs struct: adjoint (MATLAB p'), scalar vscale; arith: mtimes/conj
    @test_broken begin
        err = opnorm(p' * p - I(201))
        tol = 1e5 * eps() * vscale(p)
        err < tol
    end

    ## Test method 2 on [-1 1]:

    # Test 9 confirms that p is a Legendre polynomial:
    # needs core: restrict (interior breakpoints)
    @test_broken begin
        p = legpoly(40, [-1, 0.2, 1])
        xx = linspace(-1, 1, 10)
        P = legendre0(40, xx)
        err = norm(feval(p, xx) - P, Inf)
        err < 50 * eps() * vscale(p)
    end

    # Test 10 confirms orthogonality:
    # needs core: restrict; struct: adjoint, scalar vscale; arith: mtimes/conj
    @test_broken begin
        p = legpoly(1:100, [-1, -0.2, 0.3, 1])
        err = opnorm(p' * p - diagm(diag(p' * p)))
        err < 10 * eps() * vscale(p)
    end

    # Test 11 confirms othonormality:
    # needs core: restrict; struct: adjoint, scalar vscale; arith: mtimes/conj
    @test_broken begin
        p = legpoly(1:100, [-1, 0.145, 1], "normalize")
        err = opnorm(p' * p - I(100))
        tol = 100 * eps() * vscale(p)
        err < tol
    end

    ## Test method 2 on [-1 1] (no domain passed):

    # Test 12 confirms that p is a Legendre polynomial:
    p = legpoly(40)
    xx = linspace(-1, 1, 10)
    P = legendre0(40, xx)
    err = norm(feval(p, xx) - P, Inf)
    tol = 50 * eps() * vscale(p)
    @test err < tol

    # Test 13 confirms orthogonality:
    p = legpoly(1:100)
    # needs struct: adjoint (MATLAB p'), scalar vscale; arith: mtimes/conj
    @test_broken begin
        err = opnorm(p' * p - diagm(diag(p' * p)))
        tol = 10 * eps() * vscale(p)
        err < tol
    end

    # Test 14 confirms othonormality:
    p = legpoly(1:100, "normalize")
    # needs struct: adjoint (MATLAB p'), scalar vscale; arith: mtimes/conj
    @test_broken begin
        err = opnorm(p' * p - I(100))
        tol = 100 * eps() * vscale(p)
        err < tol
    end

    ## Test method 2 on [0 10000]:

    # Test 15 confirms orthogonality:
    # needs core: restrict; struct: adjoint, scalar vscale; arith: mtimes/conj
    @test_broken begin
        p = legpoly(1:100, [0, 155, 3333, 10000])
        err = opnorm(p' * p - diagm(diag(p' * p)))
        err < 1e6 * eps() * vscale(p)
    end

    # Test 16 confirms othonormality:
    # needs core: restrict; struct: adjoint, scalar vscale; arith: mtimes/conj
    @test_broken begin
        p = legpoly(1:100, [0, 3333, 10000], "normalize")
        err = opnorm(p' * p - I(100))
        tol = 1e4 * eps() * vscale(p)
        err < tol
    end

    ## Test method 3 on [-1 1]:

    # Test 17 confirms that p is a Legendre polynomial:
    # needs core: restrict (interior breakpoints)
    @test_broken begin
        p = legpoly(1500, [-1, -0.5, -0.3, 1])
        xx = linspace(-1, 1, 10)
        P = legendre0(1500, xx)
        err = norm(feval(p, xx) - P, Inf)
        tol = 1e6 * eps() * vscale(p)
        err < tol
    end

    # Test 18 confirms normaliztion:
    # needs core: restrict; struct: adjoint
    @test_broken begin
        p = legpoly(1500, [-1, 0, 1], "normalize")
        err = norm(p' * p - 1)
        err < 1e4 * eps() * vscale(p)
    end

    ## Test method 3 on [-1 1] (no domain passed):

    # Test 19 confirms that p is a Legendre polynomial:
    p = legpoly(1500)
    xx = linspace(-1, 1, 10)
    P = legendre0(1500, xx)
    err = norm(feval(p, xx) - P, Inf)
    tol = 1e4 * eps() * vscale(p)
    @test err < tol

    # Test 20 confirms normaliztion:
    p = legpoly(1500, "normalize")
    # needs struct: adjoint (MATLAB p')
    @test_broken begin
        err = norm(p' * p - 1)
        tol = 1e4 * eps() * vscale(p)
        err < tol
    end

    # Test 21 & 22 confirms vectorized version of METHOD 3:
    p = legpoly([1000, 1500])
    xx = linspace(-1, 1, 10)
    P1 = legendre0(1000, xx)
    P2 = legendre0(1500, xx)
    # needs core: column extraction p[:, k] (MATLAB p(:,k)); struct: scalar vscale
    @test_broken begin
        err1 = norm(feval(p[:, 1], xx) - P1, Inf)
        tol = 1e4 * eps() * vscale(p)
        err1 < tol
    end
    # needs core: column extraction p[:, k] (MATLAB p(:,k)); struct: scalar vscale
    @test_broken begin
        err2 = norm(feval(p[:, 2], xx) - P2, Inf)
        tol = 1e4 * eps() * vscale(p)
        err2 < tol
    end

    # Test 23 confirms normaliztion for vectorized version of METHOD 3:
    p = legpoly([1000, 1500], "normalize")
    # needs struct: adjoint (MATLAB p'), scalar vscale; arith: mtimes/conj
    @test_broken begin
        err = opnorm(p' * p - I(2))
        tol = 1e4 * eps() * vscale(p)
        err < tol
    end

    ## Test method 2 on [-1 1] with a row input N:

    # Test 24 confirms orthogonality:
    # needs core: restrict; struct: transpose, adjoint, scalar vscale; arith: mtimes
    @test_broken begin
        p = legpoly(reshape(collect(1:10), 10, 1), [-1, 0.2, 1])
        err = opnorm(p * p' - diagm(diag(p * p')))
        tol = 5 * eps() * vscale(p)
        err < tol
    end

    # Test 25 confirms othonormality:
    # needs core: restrict; struct: transpose, adjoint, scalar vscale; arith: mtimes
    @test_broken begin
        p = legpoly(reshape(collect(1:10), 10, 1), [-1, 0.6, 1], "normalize")
        err = opnorm(p * p' - I(10))
        tol = 10 * eps() * vscale(p)
        err < tol
    end

    # Test 26 checks empty case:
    p = legpoly([], [-1, 0.66, 1], "normalize")
    @test isempty(p)
end
