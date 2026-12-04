# Port of tests/diskfun/test_optimization.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "diskfun/optimization" begin
    pref = chebfunpref()
    tol = 20000 * pref.cheb2Prefs.chebfun2eps
    Battery = [
        (x, y) -> cos(pi * x),
        (x, y) -> cos(pi * y),
        (x, y) -> cos(pi * x) * cos(pi * y),
        (x, y) -> cos(2 * pi * x) * cos(2 * pi * y),
        (x, y) -> exp(-10 * ((x - 1 / sqrt(2))^2 + y^2)),
    ]
    Maxi = [1, 1, 1, 1, 1]
    Mini = [-1, -1, -1, -1, 0]
    for jj in eachindex(Battery)
        g = diskfun(Battery[jj])
        Y, X = minandmax2(g; nargout = 2)
        err = norm(Y[1] - Mini[jj]) + norm(Y[2] - Maxi[jj])
        @test err < tol
    end
end
