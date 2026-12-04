# Port of tests/chebfun3t/test_compose.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3t/compose" begin
    # Check that CHEBFUN3T composition operations are working.
    pref = chebfunpref()
    tol = 1000 * pref.cheb3Prefs.chebfun3eps

    f = chebfun3t((x, y, z) -> cos(x * y * z) + sin(x * y * z) + y - 0.1)

    # Multiplication
    # (MATLAB's @(x,y,z) f(x,y,z).*sin(...) evaluates the chebfun3t f on whole
    # arrays: use a VecOp.)
    exact = (x, y, z) -> (cos(x * y * z) + sin(x * y * z) + y - 0.1) *
                         sin((x - 0.1) * (y + 0.4) * (z + 0.8))
    g = chebfun3t((x, y, z) -> exact(x, y, z))
    @test norm(g - chebfun3t(VecOp((x, y, z) -> f(x, y, z) .*
                                   sin.((x .- 0.1) .* (y .+ 0.4) .* (z .+ 0.8))))) < tol

    # Sine
    exact = (x, y, z) -> sin(cos(x * y * z) + sin(x * y * z) + y - 0.1)
    g = chebfun3t((x, y, z) -> exact(x, y, z))
    @test norm(g - sin(f)) < tol

    # Cosine
    exact = (x, y, z) -> cos(cos(x * y * z) + sin(x * y * z) + y - 0.1)
    g = chebfun3t((x, y, z) -> exact(x, y, z))
    @test norm(g - cos(f)) < tol

    # Sinh
    exact = (x, y, z) -> sinh(cos(x * y * z) + sin(x * y * z) + y - 0.1)
    g = chebfun3t((x, y, z) -> exact(x, y, z))
    @test norm(g - sinh(f)) < tol

    # Cosh
    exact = (x, y, z) -> cosh(cos(x * y * z) + sin(x * y * z) + y - 0.1)
    g = chebfun3t((x, y, z) -> exact(x, y, z))
    @test norm(g - cosh(f)) < tol

    # Tanh
    exact = (x, y, z) -> tanh(-(cos(x * y * z) + sin(x * y * z) + y - 0.1))
    g = chebfun3t((x, y, z) -> exact(x, y, z))
    @test norm(g - tanh(-f)) < tol

    # Exp
    exact = (x, y, z) -> exp(cos(x * y * z) + sin(x * y * z) + y - 0.1)
    g = chebfun3t((x, y, z) -> exact(x, y, z))
    @test norm(g - exp(f)) < tol

    # Multiple operations:
    f = chebfun3t((x, y, z) -> sin(10 * x * y * z), [-1, 2, -1, 1, -3, -1])
    @test norm(f + f + f - 3 * f) < 100 * tol

    @test norm(f .* f - f .^ 2) < tol
end
