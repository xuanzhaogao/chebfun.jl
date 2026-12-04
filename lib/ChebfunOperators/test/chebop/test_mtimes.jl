# Port of tests/chebop/test_mtimes.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/mtimes" begin
    pref = chebfunpref()

    # Note that N*u where u is a chebfun or chebmatrix is tested in test_feval.

    err = zeros(7)
    ## Scalar equation:

    x = chebfun(x -> x, [0, pi], pref)
    u = sin(x)
    a = sqrt(2)
    N = chebop(u -> diff(u, 2) + cos(u))
    err[1] = norm((a * N) * u - a * (N * u))
    err[2] = norm((N * a) * u - a * (N * u))

    ## System of equations:

    N = chebop((x, u, v) -> [diff(u, 2) + cos(v); diff(v, 2) - sin(u)])
    x = chebfun(x -> x, [0, pi], pref)
    u = sin(x)
    v = exp(x)
    uv = [u; v]
    a = sqrt(2)
    err[3] = norm((a * N) * uv - a * (N * uv))
    err[4] = norm((N * a) * uv - a * (N * uv))

    ## Some things that shouldn't work:

    err[5] = try
        aaN = [a a] * N
        Inf
    catch
        0.0
    end

    err[6] = try
        NN = N * N
        Inf
    catch
        0.0
    end

    err[7] = try
        uN = u * N
        Inf
    catch
        0.0
    end

    ##

    tol = 1e-14
    for k in 1:7
        @test err[k] < tol
    end
end
