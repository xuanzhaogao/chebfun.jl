# Port of tests/chebop2/test_eulerTricomi.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
@testset "chebop2/eulerTricomi" begin
    # Check that Euler--Tricomi equation is working.
    # First, check that all the particular solutions are being calculated
    # correctly.
    prefs = chebfunpref()
    tol = 100 * prefs.techPrefs.chebfuneps

    function solve(exact, op)
        N = chebop2(op)
        N.lbc = exact(-1, :); N.rbc = exact(1, :)
        N.ubc = exact(:, 1); N.dbc = exact(:, -1)
        return N \ 0
    end

    exact = chebfun2((x, y) -> 1 + 0 * x)
    u = solve(exact, (x, y, u) -> diff(u, 2, 2) - x .* diff(u, 2, 1))
    @test norm(u - exact) < tol

    exact = chebfun2((x, y) -> y)
    u = solve(exact, (x, y, u) -> diff(u, 2, 2) - x .* diff(u, 2, 1))
    @test norm(u - exact) < tol

    exact = chebfun2((x, y) -> x)
    u = solve(exact, (x, y, u) -> diff(u, 2, 2) - x .* diff(u, 2, 1))
    @test norm(u - exact) < tol

    exact = chebfun2((x, y) -> x * y)
    u = solve(exact, (x, y, u) -> diff(u, 2, 2) - x .* diff(u, 2, 1))
    @test norm(u - exact) < tol

    exact = chebfun2((x, y) -> 3 * y^2 + x^3)
    u = solve(exact, (x, y, u) -> diff(u, 2, 2) - x .* diff(u, 2, 1))
    @test norm(u - exact) < tol

    exact = chebfun2((x, y) -> 3 * x^2 + y^3)
    u = solve(exact, (x, y, u) -> y .* diff(u, 2, 2) - diff(u, 2, 1))
    @test norm(u - exact) < tol

    exact = chebfun2((x, y) -> 3 * x^2 + y^3)
    u = solve(exact, (x, y, u) -> -y .* diff(u, 2, 2) + diff(u, 2, 1))
    @test norm(u - exact) < tol

    exact = chebfun2((x, y) -> y^3 + x^3 * y)
    u = solve(exact, (x, y, u) -> diff(u, 2, 2) - x .* diff(u, 2, 1))
    @test norm(u - exact) < tol

    exact = chebfun2((x, y) -> 6 * x * y^2 + x^4)
    u = solve(exact, (x, y, u) -> diff(u, 2, 2) - x .* diff(u, 2, 1))
    @test norm(u - exact) < tol
end
