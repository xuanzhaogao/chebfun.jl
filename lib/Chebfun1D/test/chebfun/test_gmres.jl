# Port of tests/chebfun/test_gmres.m
# Test the Chebfun implementation of GMRES for solving Lu = f, where L is an
# operator, and both f and u are chebfuns.  (Sheehan Olver)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra

@testset "chebfun/gmres" begin
    pref = chebfunpref()

    tol = pref.chebfuneps

    d = [-1, 1]
    x = chebfun(x -> x, d, pref)
    f = chebfun(x -> exp(x), d, pref)
    w = 100
    L = u -> diff(u) + 1im * w * u

    u, flag = gmres(L, f; nargout = 2)
    @test flag == 0
    # (MATLAB 1i.*w.*x; the scalar product 1i*w is formed first because a
    # nested scalar broadcast inside a Chebfun broadcast is not materialized by
    # src/compat/broadcast.jl.)
    err = abs(sum(f .* exp.((1im * w) .* x)) - (u(1) * exp(1im * w) - u(-1) * exp(-1im * w)))
    @test err < 100 * tol
end
