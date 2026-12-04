# Port of tests/diskfun/test_feval.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
using ChebfunMultivariate: _sa_meshgrid as meshgrid
using ChebfunCore: linspace
@testset "diskfun/feval" begin
    tol = 1000 * chebfunpref().cheb2Prefs.chebfun2eps
    # See the random number generator.
    Random.seed!(9)
    f = (t, r) -> sin(r^2 * cos(t) * sin(t))
    g = diskfun(f, "polar")
    R = rand(); TH = rand() * pi
    @test abs(feval(g, TH, R, "polar") - f(TH, R)) < tol
    @test abs(feval(g, TH, R, "polar") - f(TH, R)) < tol
    # feval at vectors:
    TH = 2 * pi .* rand(10) .- pi; R = 2 .* rand(10) .- 1
    @test norm(feval(g, TH, R, "polar") - f.(TH, R)) < tol
    # feval at row vectors:
    TH = pi .* rand(1, 10)
    R = rand(1, 10)
    @test norm(g(TH, R, "polar") - f.(TH, R)) < tol
    # feval at vectors:
    TH = pi .* rand(2, 10)
    R = rand(2, 10)
    @test opnorm(g(TH, R, "polar") - f.(TH, R), Inf) < tol
    # feval at meshgrid:
    TH, R = meshgrid(rand(3))
    @test opnorm(g(TH, R, "polar") - f.(TH, R), Inf) < tol
    # feval using Cartesian coordinates
    f = (x, y) -> sin(x * y)
    X, Y = meshgrid(vec(rand(3, 2) .- 0.5))
    @test opnorm(g(X, Y) - f.(X, Y), Inf) < tol
    @test opnorm(g(X, Y) - f.(X, Y), Inf) < tol
    # feval Cartesian vectors and points
    X = rand(10) .- 0.5
    Y = rand(10) .- 0.5
    @test norm(g(X, Y) - f.(X, Y), Inf) < tol
    # feval for tensors
    f = (x, y, z) -> sin(x * y) * (z^2)
    Dk = diskfun((x, y) -> sin(x * y))
    gc = (x, y, z) -> feval(Dk, x, y) .* z .^ 2
    gp = (t, r, z) -> feval(Dk, t, r, "polar") .* z .^ 2
    l1 = collect(linspace(-pi, pi, 10)); l2 = collect(linspace(0, 1, 10)); l3 = collect(linspace(0, 1, 10))
    # [tt,rr,zz] = meshgrid(l1, l2, l3)
    tt = [l1[j] for i in 1:10, j in 1:10, k in 1:10]
    rr = [l2[i] for i in 1:10, j in 1:10, k in 1:10]
    zz = [l3[k] for i in 1:10, j in 1:10, k in 1:10]
    xx = rr .* cos.(tt)
    yy = rr .* sin.(tt)
    gv = gc(xx, yy, zz)
    fv = f.(xx, yy, zz)
    gpv = gp(tt, rr, zz)
    @test norm(vec(gv) - vec(fv), Inf) < tol
    @test norm(vec(gpv) - vec(fv), Inf) < tol
    # Check for the appropriate error flag.
    # (MATLAB evaluates g(1,1) = feval(D,1,1).*z.^2, which errors in feval.)
    try
        y = feval(Dk, 1, 1)
        @test false
    catch ME
        @test ME isa ChebfunError && ME.identifier == "CHEBFUN:DISKFUN:FEVAL:pointsNotOnDisk"
    end
end
