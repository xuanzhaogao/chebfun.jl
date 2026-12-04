# Port of tests/linop/test_functionals.m
# Tests the construction and application of some functionals.
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "linop/functionals" begin
    d = [-1, 2]
    x = chebfun(x -> x, d)
    f = cos(x) ./ (1 .+ x .^ 2)

    #%
    z, e, s, dt = linop_primitiveFunctionals(d)
    A = [s - z; -2 * dt(x .^ 2)]
    Af = A * chebmatrix(f)
    @test abs(sum(f) - Af[1]) < 100 * eps()
    @test abs(-2 * (f' * x .^ 2) - Af[2]) < 100 * eps()

    #%
    A = [e(2); e(0)]
    Af = A * chebmatrix(f)
    @test abs(f(2) - Af[1]) < 100 * eps()
    @test abs(f(0) - Af[2]) < 100 * eps()
end
