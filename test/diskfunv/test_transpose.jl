# Port of tests/diskfunv/test_transpose.m
using Chebfun, Test, LinearAlgebra, Random
@testset "diskfunv/transpose" begin
    tol = 10 * chebfunpref().cheb2Prefs.chebfun2eps
    # Test empty diskfunv.
    f = diskfunv()
    @test isempty(f')
    @test isempty(transpose(f))
    if isdefined(Chebfun, :ultraS_multmat)
        # Test function
        f = diskfun((x, y) -> cos((x + 0.1) * y))
        # diskfunv
        u = grad(f)
        m, n, p = size(u')
        @test all([isinf(m), isinf(n), p == 2])
        m, n, p = size(transpose(u))
        @test all([isinf(m), isinf(n), p == 2])
        # Check transpose and ctranspose give the same results for real-valued
        # diskfunv objects.
        w = u' - transpose(u)
        Random.seed!(10); th0 = rand(); r0 = rand()
        @test norm(w(th0, r0, "polar")) < tol
        # Check transpose of transpose is the original u.
        v = transpose(u)
        @test norm(u - transpose(v)) < tol
        # Check u'*u is a diskfun.
        @test (u' * u) isa DiskFun
    else
        @test_broken false  # needs linop: ultraS_multmat (diskfun diff)
    end
end
