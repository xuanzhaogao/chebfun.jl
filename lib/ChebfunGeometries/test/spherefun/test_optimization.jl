# Port of tests/spherefun/test_optimization.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
using ChebfunCore: mexp
@testset "spherefun/optimization" begin
    pref = chebfunpref()
    tol = 5e4 * pref.cheb2Prefs.chebfun2eps

    Battery = [(x, y, z) -> cos(pi * z),
               (x, y, z) -> sin(2 * pi * z),
               (x, y, z) -> cos(pi * x),
               (x, y, z) -> cos(pi * y),
               (x, y, z) -> cos(pi * x) * cos(pi * y),
               (x, y, z) -> cos(2 * pi * x) * cos(2 * pi * y),
               (x, y, z) -> mexp(-10 * ((x - 1 / sqrt(2))^2 + (z - 1 / sqrt(2))^2 + y^2))]
    Maxi = [1, 1, 1, 1, 1, 1, 1]
    Mini = [-1, -1, -1, -1, -1, -1, 0]

    for jj in eachindex(Battery)
        f = Battery[jj]
        g = spherefun(f)
        Y, X = minandmax2(g; nargout = 2)
        err = norm(Y[1] - Mini[jj]) + norm(Y[2] - Maxi[jj])
        @test err < tol
    end

    # (MATLAB: if the Optimization Toolbox is not available, i.e., FMINCON is
    # not used, the tolerance is increased.  The Julia port always uses the
    # FMINSEARCH fallback.)
    tol = 1000 * tol

    f = spherefun((x, y, z) -> mexp(x))
    m, loc = max2(f; nargout = 2)
    @test abs(loc[1] - 0) < tol

    f = spherefun((x, y, z) -> mexp(x))
    m, loc = min2(f; nargout = 2)
    @test abs(mod(loc[1], pi) - 0) < tol
    @test abs(m - exp(-1)) < 1e-6
end
