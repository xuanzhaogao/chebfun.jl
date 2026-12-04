# Port of tests/chebop/test_gmres.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/gmres" begin
    # Test operator GMRES method.
    ##
    # Tolerance:
    pref = cheboppref()
    tol = 1e2 * pref.bvpTol

    ## Example 1: (-u_xx=f, bc=0, sum(f)==0, 0<x<1)
    dom = [0, 1]
    a = x -> 1
    c = x -> 1
    L = (x, u) -> -diff(a(x) .* diff(u)) + c(x) .* u

    # Chebop solve:
    N = chebop(L, dom)
    N.bc = 0
    f = chebfun(x -> 1 - 3 * x^2, dom)

    u = N \ f

    # Chebfun-ready gmres:
    v = gmres(N, f)

    # Errors:
    @test norm(u - v) < tol

    ## Example 2: (-(a(x)*u_x)_x=f, bc=0, sum(f)==0)
    a = x -> 2 + cos(pi * x)
    c = x -> 0 * x
    L = (x, u) -> -diff(a(x) .* diff(u)) + c(x) .* u

    # Chebop solve:
    N = chebop(L)
    N.bc = 0
    f = chebfun(x -> 1 - 3 * x^2)
    u = N \ f

    # Chebfun-ready gmres:
    v = gmres(N, f)

    # Errors:
    @test norm(u - v) < tol

    ## Example 3: (-(a(x)*u_x)_x + c(x)*u=f, bc=0, sum(f)==0)

    a = x -> 2 + cos(pi * x)
    c = x -> 1 + 10 * x .^ 2
    L = (x, u) -> -diff(a(x) .* diff(u)) + c(x) .* u

    # Chebop solve:
    N = chebop(L)
    N.bc = 0
    f = chebfun(x -> 1 - 3 * x^2)
    u = N \ f

    # Chebfun-ready gmres:
    v = gmres(N, f)

    # Errors:
    @test norm(u - v) < tol

    ## Example 4: (-(a(x)*u_x)_x + c(x)*u=f, bc=0, sum(f)~=0)
    a = x -> 2 + cos(pi * abs(x - 0.5))
    c = x -> 1 + 10 * x .^ 2
    L = (x, u) -> -diff(a(x) .* diff(u)) + c(x) .* u

    # Chebop solve:
    N = chebop(L)
    N.bc = 0
    # f = chebfun(@(x) 1-2*x.^2);
    f = chebfun(x -> abs(x) - 0.5, "splitting", "on")
    u = N \ f

    # Chebfun-ready gmres:
    v = gmres(N, f)
    @test norm(u - v) < tol

    ## Example 5: (-(a(x)*u_x)_x + c(x)*u=f, bc~=0, sum(f)~=0)
    a = x -> 2 + cos(pi * x)
    c = x -> 1 + 10 * x .^ 2
    L = (x, u) -> -diff(a(x) .* diff(u)) + c(x) .* u

    # Chebop solve:
    N = chebop(L)
    N.lbc = 1
    N.rbc = -1
    f = chebfun(x -> 1 - 2 * x^2)
    u = N \ f

    # Chebfun-ready gmres:
    v = gmres(N, f)

    @test norm(u - v) < tol

    ## Example 6: (-(a(x)*u_x)_x + c(x)*u=f, bc~=0, sum(f)~=0)
    a = x -> 2 + cos(pi * x)
    b = x -> 1 + 0 * x
    c = x -> -10 * x .^ 2
    L = (x, u) -> -diff(a(x) .* diff(u)) + b(x) .* diff(u, 1) + c(x) .* u

    # Chebop solve:
    N = chebop(L)
    N.lbc = 1
    N.rbc = -1
    f = chebfun(x -> 1 - 2 * x^2)
    u = N \ f

    # Chebfun-ready gmres:
    v = gmres(N, f)

    @test norm(u - v) < tol

    ## Example 7: Piecewise smooth solution
    a = x -> 2 + cos(pi * x)
    b = x -> abs(cos(2 * pi * x))
    c = x -> -10 * x .^ 2 + x + 1
    L = (x, u) -> -diff(a(x) .* diff(u)) + b(x) .* diff(u, 1) + c(x) .* u

    # Chebop solve:
    N = chebop(L)
    N.lbc = 1
    N.rbc = -1
    f = chebfun(x -> sin(pi * x))
    u = N \ f

    # Chebfun-ready gmres:
    v = gmres(N, f)

    @test norm(u - v) < tol
end
