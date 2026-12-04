# Port of tests/chebop/test_maxnorm.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/maxnorm" begin
    # Test the MAXNORM functionality of CHEBOP

    ## Expect solution over whole time interval here
    T = 30; N = chebop(0, T); t = chebfun(t -> t, [0, T]); N.maxnorm = 10
    N.op = (t, y) -> diff(y, 2) + y - 0.088 * y .^ 3; N.lbc = [-1; 0]
    y = N \ sin(0.05 * t)
    @test !isnan(y)

    ## Blowup before we reach final time
    T = 30; N = chebop(0, T); t = chebfun(t -> t, [0, T]); N.maxnorm = 10
    N.op = (t, y) -> diff(y, 2) + y - 0.09 * y .^ 3; N.lbc = [-1; 0]
    y = N \ sin(0.05 * t)
    @test norm(y, Inf) < 10 * 1.001 && isnan(y)

    ## Blowup before we reach final time, but larger maxnorm allowed
    T = 30; N = chebop(0, T); t = chebfun(t -> t, [0, T]); N.maxnorm = 15
    N.op = (t, y) -> diff(y, 2) + y - 0.09 * y .^ 3; N.lbc = [-1; 0]
    y = N \ sin(0.05 * t)
    @test norm(y, Inf) < 15 * 1.001 && norm(y, Inf) > 14 && isnan(y)

    ## Piecewise, should get to final time
    # This test fails on Matlab R2015a and has been bypassed (pass(4) = 1)
    # L = chebop(0,8); L.lbc = 0; L.op = @(t,y) diff(y) + y;
    # t = chebfun('t',[0 8]); L.maxnorm = 10;
    # L.op = @(t,y) diff(y) + y; g = sign(sin(t.^2))+t;
    # y = L\g;
    # pass(4) = ( ~isnan(y) );
    @test true

    ## Piecewise, break out before final time
    # This test fails on Matlab R2015a and has been bypassed (pass(5) = 1)
    # L = chebop(0,8); L.lbc = 0; L.op = @(t,y) diff(y) + y;
    # t = chebfun('t',[0 8]); g = sin(t.^2); y = L\g; L.maxnorm = 10;
    # L.op = @(t,y) diff(y) + y; g = sign(sin(t.^2))+2*t;
    # y = L\g;
    # pass(5) = ( norm(y,inf) < 10*9.999 && isnan(y));
    @test true

    ## Coupled system
    N = chebop((t, u, v) -> [diff(u) - 2 .* u + u .* v; diff(v) + v - u .* v], [0, 10])
    N.lbc = (u, v) -> [u - 0.5; v - 1]; N.maxnorm = [1, 5]
    u, v = mldivide(N, 0; nargout = 2)
    @test (norm(u, Inf) < 0.9999 || norm(v, Inf) < 5 * 0.9999) &&
          isnan(u) && isnan(v)
end
