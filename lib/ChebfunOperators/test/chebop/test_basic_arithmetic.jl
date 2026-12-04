# Port of tests/chebop/test_basic_arithmetic.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra
using ChebfunCore: eye

@testset "chebop/basic_arithmetic" begin
    # TODO: We currently only test scalar autonomous chebops.
    #       We also do not check for errors boundary conditions are dealt with.
    pref = cheboppref()

    dom = [0, 3]
    u = chebfun(sin, dom)
    A = chebop(u -> u, dom)
    B = chebop(u -> u, dom)

    # Basic plus:
    C = A + B
    @test norm(A(u) + B(u) - C(u)) == 0

    # Basic minus:
    C = A - B
    @test norm(C(u)) == 0

    # Basic uminus:
    C = -B
    @test norm(B(u) + C(u)) == 0

    # Basic times (scalar):
    C = 2 * A
    @test norm(2 * A(u) - C(u)) == 0
    C = 2 .* A
    @test norm(2 * A(u) - C(u)) == 0

    # Basic divide (scalar):
    C = A / 2
    @test norm(A(u) / 2 - C(u)) == 0
    C = A ./ 2
    @test norm(A(u) / 2 - C(u)) == 0

    # eye
    I = eye(A)
    @test norm(u - I(u)) == 0
    @test norm((A - I) * u - (A(u) - u)) == 0
end
