# Port of tests/chebop/test_autoVectorize.m
using Chebfun, Test, LinearAlgebra

@testset "chebop/autoVectorize" begin
    # Test the automatic vectorization works for CHEBOPs
    # Note: This test only checks whether things run, not the correctness of the
    # results.
    #
    # Not portable: Julia has no automatic vectorization of operators.  The
    # MATLAB operators below use `*`, `/`, `^` between functions (which the
    # chebop vectorizes); they are written with the dotted operators here and
    # the solve checks are kept.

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
    # MATLAB: @(u) diff(u, 2) - a*(1-u^2)*diff(u) + u
    fun = u -> diff(u, 2) - a * (1 - u .^ 2) .* diff(u) + u
    N = chebop(fun, d)
    N.lbc = u -> [u - 2; diff(u)]
    @test (u = N \ 0; true)

    ## Scalar problem -- IVP, pass OP after constructing.
    # MATLAB: @(x,u) diff(u, 2) - f*(1-u^2)*diff(u) + u
    fun = (x, u) -> diff(u, 2) - f .* (1 - u .^ 2) .* diff(u) + u
    N = chebop(d)
    N.op = fun
    N.lbc = u -> [u - 2; diff(u)]
    @test (u = N \ 0; true)

    ## Scalar problem -- BVP, pass OP to constructor.
    fun = u -> diff(u, 2) - a * (1 - u .^ 2) .* diff(u) + u
    N = chebop(fun, d)
    N.bc = (x, u) -> [u(0) - 2; u(1) - 3]
    @test (u = N \ 0; true)

    ## Scalar problem -- BVP, pass OP after constructing.
    # MATLAB: @(x,u) diff(u, 2) - .2*f*(1-u^2)*diff(u) + u
    fun = (x, u) -> diff(u, 2) - 0.2 * f .* (1 - u .^ 2) .* diff(u) + u
    N = chebop(d)
    N.op = fun
    N.bc = (x, u) -> [u(0) - 2; u(1) - 3]
    @test (u = N \ 0; true)

    ## Coupled problem -- BVP, pass OP to constructor, also need to vectorize BCs
    # MATLAB: @(x,u,v) [diff(u, 2) - a*u^2*diff(v); diff(v,2) + diff(u)/(v+2)^2]
    fun = (x, u, v) -> [diff(u, 2) - a * u .^ 2 .* diff(v); diff(v, 2) + diff(u) ./ (v + 2) .^ 2]
    N = chebop(fun, d)
    N.bc = (x, u, v) -> [u(0) - 2; u(1) - 3; v(0) - 1; v(1) .* feval(diff(u), 1) - 17.909]
    u0 = chebfun([2.0000, 1.5059, 1.2210, 2.0354, 3.0000], d)
    v0 = chebfun([1.0; 2.0], d)
    N.init = [u0; v0]
    @test (uv = N \ 0; true)

    ## Scalar problem -- BVP. Vectorization off, should give an error
    # MATLAB expects the error 'CHEBFUN:ADCHEBFUN:mtimes:dims' from the
    # non-vectorized u*diff(u).  Julia: keep the undotted `*`; any ChebfunError
    # or MethodError is accepted.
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
    @test err isa ChebfunError || err isa MethodError
end
