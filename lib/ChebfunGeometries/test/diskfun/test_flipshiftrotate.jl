# Port of tests/diskfun/test_flipshiftrotate.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
using ChebfunMultivariate: _sa_meshgrid as meshgrid
@testset "diskfun/flipshiftrotate" begin
    tol = 1000 * chebfunpref().cheb2Prefs.chebfun2eps
    # gaussian shifted
    f1 = (x, y) -> 10 * exp(-20 * (x - 0.5)^2 - 20 * (y + 0.5)^2)
    h1 = (x, y) -> 10 * exp(-20 * (-x - 0.5)^2 - 20 * (y + 0.5)^2)
    g1 = (x, y) -> 10 * exp(-20 * (x - 0.5)^2 - 20 * (-y + 0.5)^2)
    f = diskfun(f1)
    h = diskfun(h1)
    g = diskfun(g1)
    w = diskfun((x, y) -> x) .* (g + h + f) + diskfun((x, y) -> y)
    r1 = (x, y) -> x * (f1(x, y) + h1(x, y) + g1(x, y)) + y
    ud = diskfun((x, y) -> r1(x, -y))
    lr = diskfun((x, y) -> r1(-x, y))
    tp = diskfun((x, y) -> r1(y, x))
    @test norm(fliplr(f) - h) < tol
    @test norm(flipud(f) - g) < tol
    @test norm(flipud(w) - ud) < tol
    @test norm(fliplr(w) - lr) < tol
    @test norm(flipxy(w) - tp) < tol
    @test norm(flipdim(w, 1) - ud) < tol
    @test norm(flipdim(w, 2) - lr) < tol
    # test rotate/circshift
    th = [0, pi / 2, 5 * pi / 7, -pi / 3, -pi / 4, -5 * pi]
    theta, rad = meshgrid(trigpts(30, [-pi, pi]), chebpts(30, [0, 1]))
    wf = (t, r) -> exp(-20 * (r * cos(t) - 0.5)^2 - 20 * (r * sin(t))^2)
    f = diskfun(wf, "polar")
    for j in eachindex(th)
        g = rotate(f, th[j])
        m = circshift(f, th[j])
        @test opnorm(wf.(theta .- th[j], rad) - g(theta, rad, "polar")) < tol || norm(g - m) == 0
    end
end
