# Port of tests/diskfun/test_subsref.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "diskfun/subsref" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps
    # Evaluation at a point and test flags
    ff = (x, y) -> sin(x * (y - 0.1))
    f = diskfun(ff)
    x = 1 / sqrt(3); y = 1 / sqrt(3)
    @test abs(f(x, y) - ff(x, y)) < tol
    # try polar coords
    r = 1 / 3; t = pi / 7
    @test abs(f(t, r, "polar") - ff(r * cos(t), r * sin(t))) < tol
    @test abs(f(x, y, "cart") - ff(x, y)) < tol
    # Slices in r
    ff = (t, r) -> exp(r^2 * sin(t) * cos(t))
    f = diskfun(ff, "polar")
    th1 = 0.2
    slice1 = chebfun(rad -> ff(th1, rad))
    th2 = 1.7
    slice2 = chebfun(rad -> ff(th2, rad))
    @test norm([f(th1, :) f(th2, :)] - [slice1 slice2]) < tol
    @test norm(f([th1 th2], :) - [slice1 slice2]) < tol
    # Slices in theta
    r1 = 0.2
    slice1 = chebfun(th -> ff(th, r1), [-pi, pi], "trig")
    r2 = 0.7
    slice2 = chebfun(th -> ff(th, r2), [-pi, pi], "trig")
    @test norm(f(:, [r1 r2]) - [slice1 slice2]) < tol
    # choose negative r
    r3 = -0.7
    @test norm(f(:, r2) - f(:, r3)) < tol
    # GET properties
    f = diskfun((t, r) -> r * cos(t), "polar")
    @test norm(f.rows - chebfun(t -> cos(t), [-pi, pi], "trig")) < tol ||
          norm(f.rows + chebfun(t -> cos(t), [-pi, pi], "trig")) < tol
    @test norm(f.cols - chebfun(r -> r)) < tol || norm(f.cols + chebfun(r -> r)) < tol
    @test norm(f.domain - [-pi, pi, 0, 1]) < tol
end
