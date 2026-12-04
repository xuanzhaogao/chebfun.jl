# Port of tests/chebop/test_pcg.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/pcg" begin
    # Test operator PCG method.

    # Tolerance:
    pref = cheboppref()
    tol = 1e2 * pref.bvpTol

    ## Example 1: (-u_xx=f, bc=0, mean(f)==0)
    a = x -> 1
    c = x -> 1
    L = (x, u) -> -diff(a(x) .* diff(u)) + c(x) .* u

    # Chebop solve:
    N = chebop(L)
    N.bc = 0
    f = chebfun(x -> 1 - 3 * x^2)

    u = N \ f
    # Chebfun-ready pcg:

    v = pcg(N, f)

    # Errors:
    @test norm(u - v) < tol

    ## Example 2: (-(a(x)*u_x)_x=f, bc=0, mean(f)==0)
    a = x -> 2 + cos(pi * x)
    c = x -> 0 * x
    L = (x, u) -> -diff(a(x) .* diff(u)) + c(x) .* u

    # Chebop solve:
    N = chebop(L)
    N.bc = 0
    f = chebfun(x -> 1 - 3 * x^2)
    u = N \ f

    # Chebfun-ready pcg:
    v = pcg(N, f)

    # Errors:
    @test norm(u - v) < tol

    ## Example 3: (-(a(x)*u_x)_x + c(x)*u=f, bc=0, mean(f)==0)

    a = x -> 2 + cos(pi * x)
    c = x -> 1 + 10 * x .^ 2
    L = (x, u) -> -diff(a(x) .* diff(u)) + c(x) .* u

    # Chebop solve:
    N = chebop(L)
    N.bc = 0
    f = chebfun(x -> 1 - 3 * x^2)
    u = N \ f
    # Chebfun-ready pcg:
    v = pcg(N, f)

    # Errors:
    @test norm(u - v) < tol

    ## Example 4: (-(a(x)*u_x)_x + c(x)*u=f, bc=0, sum(f)==0, piecewise)
    a = x -> 2 + cos(pi * abs(x - 0.5))
    c = x -> 1 + 10 * x .^ 2
    L = (x, u) -> -diff(a(x) .* diff(u)) + c(x) .* u

    # Chebop solve:
    N = chebop(L)
    N.bc = 0
    # f = chebfun(@(x) 1-2*x.^2);
    f = chebfun(x -> abs(x) - 0.5, "splitting", "on")
    u = N \ f
    # Chebfun-ready pcg:
    v = pcg(N, f)
    @test norm(u - v) < tol

    ## Example 5: (-(a(x)*u_x)_x + c(x)*u=f, bc~=0, mean(f)~=0)
    a = x -> 2 + cos(pi * x)
    c = x -> 1 + 10 * x .^ 2
    L = (x, u) -> -diff(a(x) .* diff(u)) + c(x) .* u

    # Chebop solve:
    N = chebop(L)
    N.lbc = 1
    N.rbc = -1
    f = chebfun(x -> 1 - 2 * x^2)
    u = N \ f

    # Chebfun-ready pcg:
    v = pcg(N, f)

    @test norm(u - v) < tol

    ## Example 6: (-(a(x)*u_x)_x + c(x)*u=f, bc~=0, mean(f)~=0, piecewise)
    a = x -> 2 + cos(pi * x)
    c = x -> abs(cos(2 * pi * x))
    L = (x, u) -> -diff(a(x) .* diff(u)) + c(x) .* u

    # Chebop solve:
    N = chebop(L)
    N.lbc = 1
    N.rbc = -1
    f = chebfun(x -> 1 - 2 * x^2)
    u = N \ f

    # Chebfun-ready pcg:
    v = pcg(N, f)

    @test norm(u - v) < tol

    ## Example 7: (-(a(x)*u_x)_x + c(x)*u=f, bc~=0, mean(f)~=0, nonstandard domain)
    a = x -> 2 + cos(pi * x)
    c = x -> abs(cos(2 * pi * x))
    L = (x, u) -> -diff(a(x) .* diff(u)) + c(x) .* u

    # Chebop solve:
    dom = [-3 / 2, 2]
    N = chebop(L, dom)
    N.lbc = 3
    N.rbc = -1
    f = chebfun(x -> 1 - 2 * x^2, dom)
    u = N \ f

    # Chebfun-ready pcg:
    v = pcg(N, f)

    @test norm(u - v) < tol
end
