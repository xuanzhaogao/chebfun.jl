# Port of tests/chebop2/test_adaptivity.m
using Chebfun, Test, LinearAlgebra, Random
@testset "chebop2/adaptivity" begin
    # Test to check adaptivity decisions can be made by the user.
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps
    have_chebop = isdefined(Chebfun, :chebop) && isdefined(Chebfun, :linearize)

    # This is the first test so remove the warning:
    warning_off("CHEBFUN:CHEBOP2:chebop2:experimental")

    if have_chebop
        d = [-5, 1, 0, 0.1]
        N = chebop2(u -> diffy(u) + diffx(u, 3), d)
        N.dbc = x -> exp(-10 * x^2)
        N.rbc = (t, u) -> [u; diff(u)]
        N.lbc = 0
        u1 = mldivide(N, 0, 200, Inf)
        n, m = length(u1; nargout = 2)
        @test m == 200

        u2 = mldivide(N, 0, 200, 200)
        m, n = length(u2; nargout = 2)
        @test m == 200
        @test n == 200

        u3 = mldivide(N, 0, Inf, 200)
        n, m = length(u2; nargout = 2)   # (u2, as in MATLAB)
        @test n == 200

        # check small values of n:
        u4 = mldivide(N, 0, 10, 10)
        n, m = length(u4; nargout = 2)
        @test m == 10
        @test n == 10

        # check small values of n:
        u4 = mldivide(N, 0, 6, 10)
        n, m = length(u4; nargout = 2)
        @test n == 10
        @test m == 6

        # check solutions are about the same (PDE is not very numerically
        # stable because bcs do not match):
        @test norm(u1 - u2) < 20 * sqrt(tol)
        @test norm(u2 - u3) < 20 * sqrt(tol)
    else
        # needs chebop: linearize(chebop(bc, dom)) for N.rbc = (t, u) -> [u; diff(u)]
        for k in 1:10
            @test_broken false
        end
    end
end
