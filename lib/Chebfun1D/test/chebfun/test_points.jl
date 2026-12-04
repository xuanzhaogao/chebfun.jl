# Port of tests/chebfun/test_points.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra

@testset "chebfun/points" begin
    # Get preferences:
    pref = chebfunpref()

    n = 10
    tol = 10 * eps()
    r = rand(n)
    dom = [0, 1]

    for k in 1:2
        f = chebfun(r, dom, "chebkind", k)
        # (MATLAB f.points = get(f, 'points').)
        @test norm(get(f, "points") - chebpts(n, dom, k)) < tol
    end
end
