# Port of tests/chebfun3/test_subsref.m
using Chebfun, Test, LinearAlgebra

@testset "chebfun3/subsref" begin
    pref = chebfunpref()
    tol = 1e4 * pref.cheb3Prefs.chebfun3eps

    ff = (x, y, z) -> sin(x * (y - 0.1) * (z + 0.2))
    dom = [-2, 2, -3, 4, -pi, pi]
    f = chebfun3(ff, dom)
    @test abs(f(pi / 4, pi / 6, pi / 3) - ff(pi / 4, pi / 6, pi / 3)) < tol

    # needs chebfun2: chebfun2 constructor and slices f(:, :, z), f(x, :, :)
    @test_broken begin
        cross1 = chebfun2((x, y) -> sin(x * (y - 0.1) * (pi / 6 + 0.2)), dom[1:4])
        cross2 = chebfun2((x, y) -> sin(x * (y - 0.1) * (pi / 4 + 0.2)), dom[1:4])
        norm(f(:, :, pi / 6) - cross1) < tol && norm(f(:, :, pi / 4) - cross2) < tol
    end
    @test_broken begin
        cross1 = chebfun2((y, z) -> sin(pi / 4 * (y - 0.1) * (z + 0.2)), dom[3:6])
        norm(f(pi / 4, :, :) - cross1) < tol
    end
    @test_broken begin
        cross2 = chebfun2((y, z) -> sin(pi / 6 * (y - 0.1) * (z + 0.2)), dom[3:6])
        norm(f(pi / 6, :, :) - cross2) < tol
    end
    @test norm(f(:, :, :) - f) < tol

    f = chebfun3((x, y, z) -> x * y * z)
    c1 = chebfun(t -> 1 + 0 * t)
    c2 = chebfun(t -> -0.3 + 0 * t)
    c3 = chebfun(t -> 0.5 + 0 * t)
    @test norm(f(c1, c2, c3) - 1 * (-0.3) * 0.5) < tol
    @test norm(feval(f, c1, c2, c3) - f(c1, c2, c3)) < tol

    f = chebfun3((x, y, z) -> x)
    # (f.core is a 1 x 1 x 1 array; MATLAB treats it as a scalar.)
    @test norm((f.core[1] .* f.rows .* f.tubes) * f.cols - chebfun(x -> x)) < tol
    @test norm(f.domain - [-1, 1, -1, 1, -1, 1]) < tol

    f = chebfun3((x, y, z) -> x + y + z)
    err = try
        f(0.5)
        nothing
    catch ME
        ME
    end
    @test err isa ChebfunError && err.identifier == "CHEBFUN:CHEBFUN3:subsref:inputs"
    err = try
        f(0.5, 0.5)
        nothing
    catch ME
        ME
    end
    @test err isa ChebfunError && err.identifier == "CHEBFUN:CHEBFUN3:subsref:inputs"

    # needs chebfun2: chebfun2v / chebfun2 constructors
    @test_broken begin
        g = chebfun3((x, y, z) -> x + y + z, [-1, 1, -1, 1, -2, 2])
        F = chebfun2v((x, y) -> x, (x, y) -> y, (x, y) -> x + y)
        h = g(F)
        h_true = chebfun2((x, y) -> 2x + 2y)
        norm(h - h_true) < tol
    end
    @test_broken begin
        g = chebfun3((x, y, z) -> x + y + z, [-1, 1, -1, 1, -2, 2])
        f1 = chebfun2((x, y) -> x)
        f2 = chebfun2((x, y) -> y)
        f3 = f1 + f2
        h = g(f1, f2, f3)
        h_true = chebfun2((x, y) -> 2x + 2y)
        norm(h - h_true) < tol
    end

    g = chebfun3((x, y, z) -> x + y + z)
    F = chebfun3v((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z)
    h = g(F)
    @test norm(h - g) < tol

    g = chebfun3((x, y, z) -> x + y + z)
    f1 = chebfun3((x, y, z) -> x)
    f2 = chebfun3((x, y, z) -> y)
    f3 = chebfun3((x, y, z) -> z)
    h = g(f1, f2, f3)
    @test norm(h - g) < tol

    F = chebfun(t -> [t, t, t])
    g = chebfun3((x, y, z) -> x + y + z)
    h = g(F)
    h_true = chebfun(t -> 3t)
    @test norm(h - h_true) < tol

    f = chebfun(t -> t)
    g = chebfun3((x, y, z) -> x + y + z)
    h = g(f, f, f)
    h_true = chebfun(t -> 3t)
    @test norm(h - h_true) < tol

    # needs spherefun: spherefunv, spherefun
    @test_broken begin
        f = spherefunv((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z)
        g = chebfun3((x, y, z) -> x^2 + y^2 + z^2)
        h = g(f)
        h_true = spherefun((x, y, z) -> 0 * x + 1)
        norm(h - h_true) < tol
    end
end
