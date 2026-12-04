# Port of tests/chebfun3/test_optimization.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/optimization" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb3Prefs.chebfun3eps
    dom = [0, 1, 0, 1, 0, 1]
    Battery = Any[(x, y, z) -> cos(pi * x * y * z),
                  (x, y, z) -> cos(2pi * x * y * z),
                  (x, y, z) -> cos(3pi * x * y * z),
                  (x, y, z) -> cos(4pi * x * y * z),
                  (x, y, z) -> cos(5pi * x * y * z),
                  (x, y, z) -> cos(6pi * x * y * z),
                  (x, y, z) -> cos(7pi * x * y * z),
                  (x, y, z) -> sin(pi * x * y * z),
                  (x, y, z) -> cos(0 * pi * (x - y - z)^2),
                  (x, y, z) -> sin(x + y + z)]
    maxima = [1, 1, 1, 1, 1, 1, 1, 1, 1, 1]
    minima = [-1, -1, -1, -1, -1, -1, -1, 0, +1, 0]
    for j in eachindex(Battery)
        g = chebfun3(Battery[j], dom)
        Y, _ = minandmax3(g; nargout = 2)
        err = norm(Y[1] - minima[j]) + norm(Y[2] - maxima[j])
        @test err < tol
    end
end
