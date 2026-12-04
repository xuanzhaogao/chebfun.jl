# Port of tests/chebfun/test_repmat.m
using ChebfunCore, Chebfun1D, Test

@testset "chebfun/repmat" begin
    pref = chebfunpref()

    # Generate a few random points in [-1 1] to use as test values.
    seedRNG(7681)
    xr = 2 .* rand(1000) .- 1

    f = chebfun(sin, [-1, 0, 1])

    Q = repmat(f, 1, 3)
    Q_exact = x -> [sin.(x) sin.(x) sin.(x)]
    err = feval(Q, xr) - Q_exact(xr)
    @test norm(vec(err), Inf) < 10 * vscale(Q) * eps()

    Q = repmat(f, [1 3])
    Q_exact = x -> [sin.(x) sin.(x) sin.(x)]
    err = feval(Q, xr) - Q_exact(xr)
    @test norm(vec(err), Inf) < 10 * vscale(Q) * eps()

    # TODO:  Comment this in once vertcat() becomes available.
    # (Commented out in the MATLAB test as well.)
    # Q = repmat(transpose(f), 3, 1)
end
