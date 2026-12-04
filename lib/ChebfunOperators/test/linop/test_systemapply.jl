# Port of tests/linop/test_systemapply.m
# Test 2x2 systems applied to functions.
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "linop/systemapply" begin
    tol = 1e-14

    d = [-pi, pi]
    Z, I, D = linop_primitiveOperators(d)
    x = chebfun("x", d)

    #%
    A = [I+2*D^2 -D; D Z]
    B = A^2
    u = [sin(x); exp(x)]

    #%
    v = A * u
    w = A * v
    z = (B + 3 * chebmatrix_identity(B)) * u

    u1 = u[1]; u2 = u[2]

    #%
    @test norm(v[1] - (u1 + 2 * diff(u1, 2) - diff(u2))) < 50 * tol
    @test norm(v[2] - (diff(u1))) < 2 * tol
    r = w - B * u
    @test all([norm(b) for b in r.blocks] .< 1e-10 * (tol / eps()))
    r = z - w - 3 * u
    @test all([norm(b) for b in r.blocks] .< 1e-10 * (tol / eps()))
end
