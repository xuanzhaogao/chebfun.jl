# Port of tests/chebfun3/test_repeatedArithmetic.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/repeatedArithmetic" begin
    pref = chebfunpref()
    tol = 1e4 * pref.cheb3Prefs.chebfun3eps

    f = chebfun3((x, y, z) -> cos(x * y * z))
    g = chebfun3(0)
    for jj in 1:50
        g = g + f
    end
    @test norm(g - 50 * f) < 10 * tol

    g = f
    for jj in 1:10
        g = g .* f
    end
    @test norm(g - f .^ 11) < tol

    # (MATLAB's handles @(x,y,z) g(x,y,z) .* f(x,y,z) are vectorised.)
    g = f
    for jj in 1:10
        gg = g
        g = chebfun3(VecOp((x, y, z) -> gg(x, y, z) .* f(x, y, z)))
    end
    @test norm(g - f .^ 11) < tol

    for fd in 1:3
        g = f
        for jj in 1:10
            gg = g
            g = chebfun3(VecOp((x, y, z) -> gg(x, y, z) .* f(x, y, z)), "fiberDim", fd)
        end
        @test norm(g - f .^ 11) < tol
    end

    f = chebfun3((x, y, z) -> sin(x * y * z))
    g = f
    for jj in 1:20
        g = g .* f
    end
    @test norm(g - f .^ 21) < tol

    g = f
    for jj in 1:20
        gg = g
        g = chebfun3(VecOp((x, y, z) -> gg(x, y, z) .* f(x, y, z)))
    end
    @test norm(g - f .^ 21) < tol
end
