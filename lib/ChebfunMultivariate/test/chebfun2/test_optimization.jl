using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_optimization.m
@testset "chebfun2/optimization" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps
    Battery = [(x, y) -> cos(pi * x * y),
        (x, y) -> cos(2 * pi * x * y),
        (x, y) -> cos(3 * pi * x * y),
        (x, y) -> cos(4 * pi * x * y),
        (x, y) -> cos(5 * pi * x * y),
        (x, y) -> cos(6 * pi * x * y),
        (x, y) -> cos(7 * pi * x * y),
        (x, y) -> sin(pi * x * y),
        (x, y) -> cos(0 * pi * (x - y)^2),
        (x, y) -> cos(pi * (x - y)^2),
        (x, y) -> cos(2 * pi * (x - y)^2),
        (x, y) -> exp(sin(4 * pi / (1 + x)) * sin(4 * pi / (1 + y))),
        (x, y) -> log(1 + x * y),
        (x, y) -> cos(2 * pi * x * sin(pi * y)) + cos(2 * pi * y * sin(pi * x)),
        (x, y) -> (1 - x * y) / (1 + x^2 + y^2),
        (x, y) -> cos(pi * x * y^2) * cos(pi * y * x^2),
        (x, y) -> cos(2 * pi * x * y^2) * cos(2 * pi * y * x^2),
        (x, y) -> cos(3 * pi * x * y^2) * cos(3 * pi * y * x^2),
        (x, y) -> (x - y) / (2 - x^2 + y^2) + (y - x) / (2 - y^2 + x^2),
        (x, y) -> exp(-y * x^2) + exp(-x * y^2),
        (x, y) -> exp((1 - x^2) / (1 + y^2)) + exp((1 - y^2) / (1 + x^2)),
        (x, y) -> mpower(10.0, -x * y),
        (x, y) -> mpower(10.0, -10 * x * y),
        (x, y) -> sin(x + y)]
    Maxi = [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, exp(1), log(2), 2, 1, 1, 1, 1, 2 / 3, 2,
        2 * exp(1), 1, 1, 1]
    Mini = [-1, -1, -1, -1, -1, -1, -1, 0, 1, -1, -1, exp(-1), 0, -2, 0,
        -0.132504231754118, -0.449023014530046, -0.805912853597402, 0, 2 * exp(-1), 2,
        10^-1, 10^-10, 0]
    err = zeros(length(Battery))
    for jj in 1:length(Battery)
        f = Battery[jj]
        g = chebfun2(f, [0, 1, 0, 1])
        Y, X = minandmax2(g; nargout = 2)
        err[jj] = norm(Y[1] - Mini[jj]) + norm(Y[2] - Maxi[jj])
    end
    @test all(err .< tol)
end
