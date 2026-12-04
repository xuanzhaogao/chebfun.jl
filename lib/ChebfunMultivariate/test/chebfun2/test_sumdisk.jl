using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_sumdisk.m
using SpecialFunctions: besselj
@testset "chebfun2/sumdisk" begin
    tol = 100 * eps()  # intentionally scaled to macheps, not chebfun2eps
    TestFn = [
        ("Exp fn", (x, y) -> exp(-30 * (x^2 + y^2)), [0, 3, 0, 3], 0.10471975511965049555, 6.5047850792584266207e-08),
        ("Bessel fn", (x, y) -> besselj(0, 10 * sqrt(x^2 + y^2)), [-2, 0, -2, 0], 0.027314731999093719295, 0.0041123909829739284383),
        ("Cos fn 1", (x, y) -> 0.3 * cos(2 * (x^2 + y^2) / sqrt(2)), [-2, 2, -2, 2], 0.65827927025174792774, -0.39064683099739677674),
        ("Runge fn", (x, y) -> 1 / (0.1 + 4 * (x^2 + y^2)), [1, 2, 3, 4], 2.916632680833628477, 0.013635312695040419442),
        ("Cos fn 2", (x, y) -> (1.25 + cos(5 * y)) / (6 + 6 * (3 * x - 1)^2), [-1, 2, -2, 1], 0.25256231557730668413, 0.49034148647026926104),
        ("test fn 1", (x, y) -> (1 / 3) * cos(x * 2 - y^2), [1, 2, 1, 2], 0.55528384075791314967, 0.128338166277416732),
        ("test fn 2", (x, y) -> (1 / 3) * sin(x - y) * cos(x + y), [1, 3, 0.5, 1], -1.5039590903762663915e-15, -0.18366707024222650446),
        ("test fn 3", (x, y) -> x^2 + y - 0.5, [-0.5, 0, -3, 0], -0.785398163397448279, -2.2641556429192055688),
        ("test fn 4", (x, y) -> 2 * cos(10 * x) * sin(10 * y) + sin(10 * x * y), [2, 4, 2, 4], -7.4348211066127805474e-17, -0.037050942948795864695),
        ("even fn", (x, y) -> exp(-50 * x^2) + 0.75 * exp(-50 * y^2) + 0.75 * exp(-50 * x^2) * exp(-50 * y^2), [-2, 4, -2, 4], 0.92002342600094488834, 2.5268118478733239129),
        ("odd fn", (x, y) -> (sin(x) + sin(y)) * (exp(x^2)), [0, 1, -1, 5], -5.4916678097886341414e-15, 4.9596747009976374088),
        ("const fn", (x, y) -> 1, [-3, 3, -1, 4], 3.1415926535897922278, 23.561944901923439488),
        ("linear fn", (x, y) -> x + y, [-3, 0, 0, 3], -5.7041142608718533452e-15, -1.9505843168704083829e-14),
        ("quadratic fn 3", (x, y) -> x^2 + y^2, [-0.5, 0, -3, 0], 1.5707963267948974462, 3.4054373491061209478),
        ("trigfun fn 1", (x, y) -> cos(pi * x) + sin(pi * y), [1, 3, 1, 3], 0.56923068635950269112, 0.56923068635950269112),
        ("trigfun fn 2", (x, y) -> cos(pi * x) * sin(pi * y), [0, 6, 0, 4], -2.9264458932044042777e-17, -7.3509610067165625678e-16),
        ("trigfun fn 3", (x, y) -> (cos(2 * pi * x))^2 + sin(pi * y), [1.5, 3.5, -1, 3], 1.5321636228988491091, 3.0643272457977017709),
        ("trigfun fn 4", (x, y) -> 1 / (sin(2 * pi * x) + 2), [10, 12, -2, 2], 1.8200461512756580529, 3.6400923025513156617),
    ]
    # (MATLAB tests err < tol*vscale, without abs, as below.)
    for I in 1:14
        f = TestFn[I][2]
        f_Chebfun2 = chebfun2(f, [-1, 1, -1, 1])
        err = TestFn[I][4] - sumdisk(f_Chebfun2)
        @test err < tol * vscale(f_Chebfun2)
    end
    for I in 15:18
        f = TestFn[I][2]
        f_Chebfun2 = chebfun2(f, "trig")
        err = TestFn[I][4] - sumdisk(f_Chebfun2)
        @test err < tol * vscale(f_Chebfun2)
    end
    for I in 1:14
        f = TestFn[I][2]
        f_Chebfun2 = chebfun2(f, TestFn[I][3])
        err = TestFn[I][5] - sumdisk(f_Chebfun2)
        @test err < tol * vscale(f_Chebfun2)
    end
    for I in 15:18
        f = TestFn[I][2]
        f_Chebfun2 = chebfun2(f, TestFn[I][3], "trig")
        err = TestFn[I][5] - sumdisk(f_Chebfun2)
        @test err < tol * vscale(f_Chebfun2)
    end
end
