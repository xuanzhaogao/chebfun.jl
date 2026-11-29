# Port of tests/diskfunv/test_conj_imag_real.m
using Chebfun, Test, LinearAlgebra, Random
@testset "diskfunv/conj_imag_real" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps
    if isdefined(Chebfun, :ultraS_multmat)
        # Test function
        f = diskfun((x, y) -> cos((x + 0.1) * y))
        # diskfunv
        u = grad(f)
        # Get some random points on the disk for testing.
        Random.seed!(7); r0 = rand(); th0 = pi * (2 * rand() - 1)
        # u is real so conjugate is real and same as u
        v = conj(u)
        @test norm(u(th0, r0, "polar") - v(th0, r0, "polar")) < tol
        # u is real so real(u) is the same as u
        v = real(u)
        @test norm(u(th0, r0, "polar") - v(th0, r0, "polar")) < tol
        # u is real so imag(u) is zero
        v = imag(u)
        @test norm(v) < tol
    else
        @test_broken false  # needs linop: ultraS_multmat (diskfun diff)
    end
end
