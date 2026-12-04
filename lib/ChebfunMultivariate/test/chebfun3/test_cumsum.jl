# Port of tests/chebfun3/test_cumsum.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/cumsum" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb3Prefs.chebfun3eps

    # Check cumsum on cube domain ([x, y, z] = cheb.xyz)
    x = chebfun3((x, y, z) -> x); y = chebfun3((x, y, z) -> y); z = chebfun3((x, y, z) -> z)
    @test norm(cumsum(x) - 0.5 * (x .^ 2 - 1)) < tol
    @test norm(cumsum(x, 1) - 0.5 * (x .^ 2 - 1)) < tol
    @test norm(cumsum(x, 2) - x .* (y + 1)) < tol
    @test norm(cumsum(x, 3) - x .* (z + 1)) < tol
    @test norm(cumsum(y) - y .* (x + 1)) < tol
    @test norm(cumsum(y, 1) - y .* (x + 1)) < tol
    @test norm(cumsum(y, 2) - 0.5 * (y .^ 2 - 1)) < tol
    @test norm(cumsum(y, 3) - y .* (z + 1)) < tol
    @test norm(cumsum(z) - z .* (x + 1)) < tol
    @test norm(cumsum(z, 1) - z .* (x + 1)) < tol
    @test norm(cumsum(z, 2) - z .* (y + 1)) < tol
    @test norm(cumsum(z, 3) - 0.5 * (z .^ 2 - 1)) < tol

    # Check cumsum on rectangular box domain
    dom = [-1.1, 2, -0.2, 3, 5, 6]
    x = chebfun3((x, y, z) -> x, dom)
    y = chebfun3((x, y, z) -> y, dom)
    z = chebfun3((x, y, z) -> z, dom)
    @test norm(cumsum(x) - 0.5 * (x .^ 2 - (-1.1)^2)) < tol
    @test norm(cumsum(x, 1) - 0.5 * (x .^ 2 - (-1.1)^2)) < tol
    @test norm(cumsum(x, 2) - x .* (y + 0.2)) < tol
    @test norm(cumsum(x, 3) - x .* (z - 5)) < tol
    @test norm(cumsum(y) - y .* (x + 1.1)) < tol
    @test norm(cumsum(y, 1) - y .* (x + 1.1)) < tol
    @test norm(cumsum(y, 2) - 0.5 * (y .^ 2 - (-0.2)^2)) < tol
    @test norm(cumsum(y, 3) - y .* (z - 5)) < tol
    @test norm(cumsum(z) - z .* (x + 1.1)) < tol
    @test norm(cumsum(z, 1) - z .* (x + 1.1)) < tol
    @test norm(cumsum(z, 2) - z .* (y + 0.2)) < tol
    @test norm(cumsum(z, 3) - 0.5 * (z .^ 2 - 5^2)) < tol

    # Check that a triple cumsum is a cumsum3
    f = sin((x - 0.1) .* (y + 0.1) .* (z + 0.1))
    @test norm(cumsum(cumsum(cumsum(f), 2), 3) - cumsum3(f)) < tol
    @test norm(cumsum(cumsum(cumsum(f, 1), 2), 3) - cumsum3(f)) < tol

    # Look in one direction and make sure we get the right thing:
    f = chebfun(x -> exp(x))
    f3 = chebfun3((x, y, z) -> exp(x))
    g = cumsum(f)
    g3 = cumsum(f3)
    g3x = g3(:, 0, 0.3)
    @test norm(g3x - g) < tol
end
