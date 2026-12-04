# Port of tests/misc/test_coeffs2vals.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra

@testset "misc/coeffs2vals" begin
    # test various coeffs2vals, vals2coeffs, vals2vals, and coeffs2coeffs codes.
    pref = chebfunpref()
    tol = 1000 * eps()

    f = chebfun(exp)
    N = length(f)
    # MATLAB: c_cheb = chebcoeffs(f), c_leg = legcoeffs(f).  For a one-piece
    # chebfun these are the chebtech coefficients and cheb2leg of them
    # (@chebtech/legcoeffs.m).
    c_cheb = vec(f.funs[1].onefun.coeffs)
    c_leg = cheb2leg(c_cheb)
    v_leg = f(legpts(N))
    v_cheb1 = f(chebpts(N, 1))
    v_cheb2 = f(chebpts(N, 2))

    @test norm(c_leg - chebcoeffs2legcoeffs(c_cheb), Inf) < tol
    @test norm(c_leg - legvals2legcoeffs(v_leg), Inf) < tol
    @test norm(c_leg - chebvals2legcoeffs(v_cheb1, 1), Inf) < tol
    @test norm(c_leg - chebvals2legcoeffs(v_cheb2, 2), Inf) < tol

    @test norm(c_cheb - legcoeffs2chebcoeffs(c_leg), Inf) < tol
    @test norm(c_cheb - legvals2chebcoeffs(v_leg), Inf) < tol
    @test norm(c_cheb - chebvals2chebcoeffs(v_cheb1, 1), Inf) < tol
    @test norm(c_cheb - chebvals2chebcoeffs(v_cheb2, 2), Inf) < tol

    @test norm(v_leg - legcoeffs2legvals(c_leg), Inf) < tol
    @test norm(v_leg - chebcoeffs2legvals(c_cheb), Inf) < tol
    @test norm(v_leg - chebvals2legvals(v_cheb1, 1), Inf) < tol
    @test norm(v_leg - chebvals2legvals(v_cheb2, 2), Inf) < tol

    @test norm(v_cheb1 - legcoeffs2chebvals(c_leg, 1), Inf) < tol
    @test norm(v_cheb1 - chebcoeffs2chebvals(c_cheb, 1), Inf) < tol
    @test norm(v_cheb1 - legvals2chebvals(v_leg, 1), Inf) < tol
    @test norm(v_cheb1 - chebvals2chebvals(v_cheb2, 2, 1), Inf) < tol

    @test norm(v_cheb2 - legcoeffs2chebvals(c_leg, 2), Inf) < tol
    @test norm(v_cheb2 - chebcoeffs2chebvals(c_cheb, 2), Inf) < tol
    @test norm(v_cheb2 - legvals2chebvals(v_leg, 2), Inf) < tol
    @test norm(v_cheb2 - chebvals2chebvals(v_cheb1, 1, 2), Inf) < tol
end
