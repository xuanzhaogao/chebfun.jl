# Port of tests/diskfun/test_diff.m
using Chebfun, Test, LinearAlgebra
using Chebfun: mpower
using Chebfun: _sa_meshgrid as meshgrid
@testset "diskfun/diff" begin
    tol = 2e2 * chebfunpref().cheb2Prefs.chebfun2eps
    getPoints = function (m, n)
        x = trigpts(2 * n, [-pi, pi])
        y = chebpts(m)
        y = y[ceil(Int, m / 2):end]
        return x, y
    end
    SampleError = function (h, g)
        m = 7
        n = m - 1
        x, y = getPoints(m, n)
        L2, T2 = meshgrid(x, y)
        F = h.(L2, T2)
        approx = fevalm(g, x, y)
        return norm(vec(F) - vec(approx), Inf)
    end
    # Wrap Cartesian f so it can be evaluated in polar coordinates
    redefine_function_handle = f -> ((th, r) -> diskfun_pol2cartf(f, th, r))
    if isdefined(Chebfun, :ultraS_multmat)
        # Simple tests:
        f = diskfun((th, r) -> mpower(r, 3) * (sin(th) + cos(th)), "polar")
        fx = diff(f, 1)
        exact = (th, r) -> r^2 * (2 * (cos(th))^2 + 2 * sin(th) * cos(th) + 1)
        @test SampleError(exact, fx) < tol
        fy = diff(f, 2)
        exact = (th, r) -> r^2 * (3 * sin(th)^2 + cos(th)^2 + 2 * sin(th) * cos(th))
        @test SampleError(exact, fy) < tol
        a = pi / 4  # constant derivatives
        f = diskfun((th, r) -> r * sin((th - a)), "polar")
        fx = diff(f, 1)
        exact = (th, r) -> -sin(a) + 0 * th
        @test SampleError(exact, fx) < tol
        fy = diff(f, 2)
        exact = (th, r) -> cos(a) + 0 * th
        @test SampleError(exact, fy) < tol
        # Gaussian
        g = (x, y) -> 4 / pi * exp(-4 * ((x - 0.3)^2 + (y + 0.4)^2))
        f = diskfun(g)
        # dx using diff(f, 1)
        fx = diff(f, 1)
        exact = (x, y) -> -32 / pi * (x - 0.3) * exp(-4 * ((x - 0.3)^2 + (y + 0.4)^2))
        exact = redefine_function_handle(exact)
        @test SampleError(exact, fx) < 2e1 * tol
        # dx using diffx(f)
        fx = diffx(f)
        @test SampleError(exact, fx) < 2e1 * tol
        # dy using diff(f, 2)
        fy = diff(f, 2)
        exact = (x, y) -> -32 / pi * (y + 0.4) * exp(-4 * ((x - 0.3)^2 + (y + 0.4)^2))
        exact = redefine_function_handle(exact)
        @test SampleError(exact, fy) < 2e1 * tol
        # dy using diffy(f)
        fy = diffy(f)
        @test SampleError(exact, fy) < 2e1 * tol
    else
        @test_broken false  # needs linop: ultraS_multmat (diskfun diff)
    end
end
