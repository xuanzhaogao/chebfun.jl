using Chebfun, Test, LinearAlgebra, Random
using Chebfun: linspace, _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_poisson.m
@testset "chebfun2/poisson" begin
    pref = chebfunpref()
    tol = 1e4 * pref.cheb2Prefs.chebfun2eps
    # One-argument syntax (RHS):  (adaptive: needs chebop2)
    v = chebfun2((x, y) -> (1 - x^2) * (1 - y^2) * cos(2 * pi * x * y))
    f = lap(v)
    @test_broken (u = chebfun2_poisson(f); norm(u - v) < tol)  # needs chebop2: setupLaplace
    # Two-argument syntax (RHS + Dirichlet data):  (adaptive: needs chebop2)
    v = chebfun2((x, y) -> cos(2 * pi * x * y))
    f = lap(v)
    @test_broken (u = chebfun2_poisson(f, v); norm(u - v) < tol)  # needs chebop2: setupLaplace
    # Full syntax:  (needs chebop2: adiShifts, adi, fadi, bartelsStewart)
    m = 101
    n = 101
    v = chebfun2((x, y) -> (1 - x^2) * (1 - y^2) * cos(2 * pi * x * y))
    f = lap(v)
    @test_broken (u = chebfun2_poisson(f, 0, m, n); norm(u - v) < tol)
    # Rectangular discretization sizes:
    m = 87
    n = 101
    v = chebfun2((x, y) -> (1 - x^2) * (1 - y^2) * cos(2 * pi * x * y))
    f = lap(v)
    @test_broken (u = chebfun2_poisson(f, 0, m, n); norm(u - v) < tol)
    # Nonstandard rectangular domain:
    m = 99
    n = 101
    a = -3
    b = 1
    c = 4
    d = 4.2
    v = chebfun2((x, y) -> (x - a) * (x - b) * (y - c) * (y - d) * cos(2 * pi * x * y), [a, b, c, d])
    f = lap(v)
    @test_broken (u = chebfun2_poisson(f, 0, m, n); norm(u - v) < tol)
    # Nonzero, but constant, Dirichlet data:
    v = chebfun2((x, y) -> (x - a) * (x - b) * (y - c) * (y - d) * cos(2 * pi * (x + y)) + 1, [a, b, c, d])
    f = lap(v)
    @test_broken (u = chebfun2_poisson(f, 1, m, n); norm(u - v) < tol)
    # General Dirichlet data, given as function handle:
    m = 201
    n = 201
    p = (x, y) -> x * y + cos(3 * x^2 * (y - 0.2))
    v = chebfun2(p, [a, b, c, d])
    f = lap(v)
    @test_broken (u = chebfun2_poisson(f, p, m, n); norm(u - v) < tol)
    # General Dirichlet data, given as chebfun2:
    m = 201
    n = 202
    v = chebfun2(p, [a, b, c, d])
    f = lap(v)
    @test_broken (u = chebfun2_poisson(f, v, m, n); norm(u - v) < tol)
    # Check the syntax to chebfun2.poisson works:
    @test_broken (u1 = chebfun2_poisson(f, v); u2 = chebfun2_poisson(f, v, n);
                  u3 = chebfun2_poisson(f, v, m, n); u4 = chebfun2_poisson(f, v, n, "adi");
                  u5 = chebfun2_poisson(f, v, n, "fadi"); u6 = chebfun2_poisson(f, v, m, n, "adi");
                  u7 = chebfun2_poisson(f, v, m, n, "fadi");
                  u8 = chebfun2_poisson(f, v, m, n, "bartelsStewart");
                  norm(u1 - u2) < tol && norm(u2 - u3) < tol && norm(u3 - u4) < tol &&
                  norm(u4 - u5) < tol && norm(u5 - u6) < tol && norm(u6 - u7) < tol &&
                  norm(u7 - u8) < tol)
end
