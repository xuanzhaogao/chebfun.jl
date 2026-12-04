# Port of tests/chebop/test_autoVectorize.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/autoVectorize" begin
    # Test the automatic vectorization works for CHEBOPs
    # Note: This test only checks whether things run, not the correctness of the
    # results.

    ## Setup
    # Domain and some of CHEBFUNs
    d = [0, 1]
    x = chebfun(x -> x, d)
    f = exp(sin(4 * x))
    g = cos(x .^ 2) .^ 2
    h = 1 ./ (5 + x .^ 2)
    u = sin(5 * x .^ 2)
    v = exp(x / 2)
    # Some parameters
    a = 5
    b = 4 * pi
    c = -5 * exp(1)

    ## Scalar problem -- IVP, pass OP to constructor.
    fun = u -> diff(u, 2) - a * (1 - u^2) * diff(u) + u
    N = chebop(fun, d)
    N.lbc = u -> [u - 2; diff(u)]
    @test (u = N \ 0; true)

    ## Scalar problem -- IVP, pass OP after constructing.
    fun = (x, u) -> diff(u, 2) - f * (1 - u^2) * diff(u) + u
    N = chebop(d)
    N.op = fun
    N.lbc = u -> [u - 2; diff(u)]
    @test (u = N \ 0; true)

    ## Scalar problem -- BVP, pass OP to constructor.
    fun = u -> diff(u, 2) - a * (1 - u^2) * diff(u) + u
    N = chebop(fun, d)
    N.bc = (x, u) -> [u(0) - 2; u(1) - 3]
    @test (u = N \ 0; true)

    ## Scalar problem -- BVP, pass OP after constructing.
    fun = (x, u) -> diff(u, 2) - 0.2 * f * (1 - u^2) * diff(u) + u
    N = chebop(d)
    N.op = fun
    N.bc = (x, u) -> [u(0) - 2; u(1) - 3]
    @test (u = N \ 0; true)

    ## Coupled problem -- BVP, pass OP to constructor, also need to vectorize BCs
    fun = (x, u, v) -> [diff(u, 2) - a * u^2 * diff(v); diff(v, 2) + diff(u) / (v + 2)^2]
    N = chebop(fun, d)
    N.bc = (x, u, v) -> [u(0) - 2; u(1) - 3; v(0) - 1; v(1) * feval(diff(u), 1) - 17.909]
    u0 = chebfun([2.0000, 1.5059, 1.2210, 2.0354, 3.0000], d)
    v0 = chebfun([1.0; 2.0], d)
    N.init = [u0; v0]
    @test (uv = N \ 0; true)

    ## Scalar problem -- BVP. Vectorization off, should give an error
    fun = u -> diff(u, 2) - u * diff(u)
    N = chebop(d)
    N.vectorize = false
    N.op = fun
    N.bc = (x, u) -> [u(0) - 2; u(1) - 3]
    err = try
        u = N \ 0
        # We should have been able to solve this!
        nothing
    catch e
        e
    end
    @test err isa ChebfunError && err.identifier == "CHEBFUN:ADCHEBFUN:mtimes:dims"

    # Multiplication by the independent variable also uses vectorization.
    N = chebop((x, u) -> diff(u, 2) + x * u^2, d, 0, 0)
    Ndot = chebop((x, u) -> diff(u, 2) + x .* u .^ 2, d, 0, 0)
    u = N \ 1
    @test norm(u - (Ndot \ 1), Inf) < 1e-12

    # MATLAB returns a complex coefficient for a negative fractional power.
    N = chebop((x, u) -> (-4)^0.5 * u, d)
    @test norm(N(chebfun(1, d)) - 2im, Inf) < 5eps()
    @test norm((N \ (2im)) - 1, Inf) < 5eps()

    # Literal negative powers of complex integer coefficients work in a solve.
    N = chebop((x, u) -> (1 + im)^-1 * u, d)
    @test norm(N(chebfun(1, d)) - (0.5 - 0.5im), Inf) < 5eps()
    @test norm((N \ (0.5 - 0.5im)) - 1, Inf) < 5eps()

    # These coefficients evaluate to one in MATLAB R2025a.
    for op in ((x, u) -> (1 + 1 / (1 + (-4)^Inf)) * u,
               (x, u) -> (1 + 1 / (1 + complex(0.0)^-1)) * u,
               (x, u) -> (1 + 1 / (1 + complex(0.0) .^ -1)) .* u)
        N = chebop(op, d)
        @test norm(N(chebfun(1, d)) - 1, Inf) < 5eps()
        @test norm((N \ 1) - 1, Inf) < 5eps()
    end

    # A broadcast with real and complex values must be usable by LAPACK.
    N = chebop((x, u) -> first(svdvals([-4, 4]^[0.5 -1])) * u, d)
    @test norm(N(chebfun(1, d)) - 2.8395401478850966, Inf) < 5eps()
end
