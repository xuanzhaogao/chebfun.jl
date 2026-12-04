# Port of tests/chebop/test_bcVectorInput.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/bcVectorInput" begin
    # Test specifying BCs with a vector

    ## Nonlinear second order problem, first as an IVP
    N = chebop((x, u) -> diff(u, 2) + u .^ 2, [0.5, 2])
    N.lbc = [0.1; -1]
    u = N \ 0
    @test abs(u(0.5) - 0.1) + abs(feval(diff(u), 0.5) + 1) < 5e-10

    ## Specify both lbc and rbc
    N.lbc = 0.2
    N.rbc = -0.2
    u = N \ 0
    @test abs(u(0.5) - 0.2) + abs(u(2) + 0.2) < 1e-13

    ## Fourth order problem, first as an IVP
    N = chebop((x, u) -> diff(u, 4) + sin(u), [0.6, 3])
    N.lbc = [0.1; 1; 3.2; -2]
    u = N \ 0
    @test abs(u(0.6) - 0.1) + abs(feval(diff(u), 0.6) - 1) +
          abs(feval(diff(u, 2), 0.6) - 3.2) + abs(feval(diff(u, 3), 0.6) + 2) < 2e-7

    ## Now as a BVP
    # (MATLAB row vectors [0.1 1] -> 1 x 2 matrices.)
    N.lbc = [0.1 1]
    N.rbc = [-0.1 1]
    u = N \ 0
    @test abs(u(0.6) - 0.1) + abs(feval(diff(u), 0.6) - 1) +
          abs(u(3) + 0.1) + abs(feval(diff(u), 3) - 1) < 1e-11

    ## Both in one go:
    N.lbc = nothing
    N.rbc = nothing
    N.bc = [0.2 0.8]
    u = N \ 0
    @test abs(u(0.6) - 0.2) + abs(feval(diff(u), 0.6) - 0.8) +
          abs(u(3) - 0.2) + abs(feval(diff(u), 3) - 0.8) < 1e-11

    ## First order systems are supported
    N = chebop((x, u, v) -> [diff(u) + v; diff(v) - u])
    N.lbc = [1; 2]
    u, v = mldivide(N, 0; nargout = 2)
    @test abs(u(-1) - 1) + abs(v(-1) - 2) < 1e-11

    ## First order system (more variables)
    N = chebop((x, u, v, w, y) -> [diff(u) + v; diff(v) - w; diff(w) - y; diff(y) - u])
    N.rbc = [1; 2; 4; 3]
    u, v, w, y = mldivide(N, 0; nargout = 4)
    @test abs(u(1) - 1) + abs(v(1) - 2) + abs(w(1) - 4) +
          abs(y(1) - 3) < 1e-11

    ## First order system (more variables), test rbc
    N = chebop((x, u, v, w, y) -> [diff(u) + v; diff(v) - w; diff(w) - y; diff(y) - u])
    N.rbc = [1; 2; 4; 3]
    u, v, w, y = mldivide(N, 0; nargout = 4)
    @test abs(u(1) - 1) + abs(v(1) - 2) + abs(w(1) - 4) +
          abs(y(1) - 3) < 1e-11

    ## Higher order systems are not supported
    N = chebop((x, u, v) -> [diff(u, 2) + v; diff(v) - u])
    N.lbc = [1; 3; 2]
    err = try
        u, v = mldivide(N, 0; nargout = 2)
        nothing
    catch e
        e
    end
    @test err isa ChebfunError &&
          err.identifier == "CHEBFUN:CHEBOP:parseBC:numberOfConditions"
end
