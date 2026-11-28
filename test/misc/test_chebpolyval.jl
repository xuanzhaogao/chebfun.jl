# Port of tests/misc/test_chebpolyval.m
using Chebfun, Test, LinearAlgebra, Random

@testset "misc/chebpolyval" begin
    # NOTE: Since CHEBPOLYVAL() is basically a wrapper to CHEBTECH/FEVAL(), this
    # is just a simple test.
    pref = chebfunpref()

    # Init:
    seedRNG(42)
    tol = 10 * pref.chebfuneps

    # Use CHEBPOLYVAL():
    n = 10
    c = rand(10, 2)
    x = rand(3, 3)
    fx1 = chebpolyval(c, x)

    # MATLAB uses T = chebpoly(0:9); Tc = T*flipud(c); fx2 = feval(Tc, x).
    # Equivalent: sum_k c(end-k, :) T_k(x), with T_k(x) = cos(k acos(x)).
    cf = c[end:-1:1, :]
    xv = vec(x)
    fx2 = zeros(length(xv), 2)
    for k in 0:9
        fx2 .+= cos.(k .* acos.(xv)) .* transpose(cf[k+1, :])
    end

    # Error:
    err = Chebfun.mnorm(fx1 - fx2, Inf)
    @test err < n * tol

    # pass(2): chebpolyval(c, chebfun('x')) needs chebfun objects -- skipped.
end
