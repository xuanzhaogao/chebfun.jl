# Port of tests/bndfun/test_compose.m
# (MATLAB uses a row vector x; here x is a column, and MATLAB's norms of the
# resulting 1 x (n*m) rows are the vector norms of vec(err).)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct, feval, compose, linspace
using Base: get

@testset "bndfun/compose" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))

    # Set the domain
    dom = [-2.0, 7.0]
    x = linspace(dom[1], dom[2], 1000)

    # Compose a scalar-valued BNDFUN object with sin(x):
    f = bndfun(x -> x, MStruct(domain = dom))
    g = compose(f, sin, nothing, nothing, pref)
    h = x -> sin(x)
    @test norm(h.(x) - feval(g, x), Inf) < 10 * vsm(g) * eps()

    # Compose an array-valued BNDFUN object with sin(x):
    f = bndfun(x -> [x, x], MStruct(domain = dom))
    g = compose(f, sin, nothing, nothing, pref)
    err = feval(g, x) - [sin.(x) sin.(x)]
    @test norm(vec(err), Inf) < 10 * vsm(g) * eps()

    # Compose an array-valued BNDFUN object with sin(x):
    f = bndfun(x -> [x, x^2], MStruct(domain = dom))
    g = compose(f, sin, nothing, nothing, pref)
    @test norm(vec(sin.([x x .^ 2]) - feval(g, x)), Inf) < 1e2 * vsm(g) * eps()

    # Compose an array-valued BNDFUN object with sin(x):
    f = bndfun(x -> [x, x, x^2], MStruct(domain = dom))
    g = compose(f, sin, nothing, nothing, pref)
    @test norm(vec(sin.([x x x .^ 2]) - feval(g, x)), Inf) < 1e2 * vsm(g) * eps()

    # Compose 2 BNDFUN objects with a binary function:
    f1 = bndfun(x -> sin(x), MStruct(domain = dom))
    f2 = bndfun(x -> cos(x), MStruct(domain = dom))
    g = compose(f1, +, f2, nothing, pref)
    h = x -> sin(x) + cos(x)
    @test norm(h.(x) - feval(g, x), Inf) < 10 * vsm(g) * eps()

    # Compose 2 array-valued BNDFUN objects with a binary function:
    f1 = bndfun(x -> [sin(x), cos(x)], MStruct(domain = dom))
    f2 = bndfun(x -> [cos(x), exp(x)], MStruct(domain = dom))
    g = compose(f1, *, f2, nothing, pref)
    h = bndfun(x -> [sin(x) * cos(x), cos(x) * exp(x)], MStruct(domain = dom))
    @test norm(vec(feval(h, x) - feval(g, x))) < 1e2 * vsm(g) * eps()

    # Compose f(g), when f and g are BNDFUN objects:
    f = bndfun(x -> x^2, MStruct(domain = dom))
    g = bndfun(x -> sin(x), MStruct(domain = [0, dom[2]^2]))
    h = compose(f, g)
    @test norm(feval(h, x) - sin.(x .^ 2), Inf) < 1e2 * vsm(h) * eps()

    # Compose f(g), when f and g are BNDFUN objects and g is array-valued:
    f = bndfun(x -> x^2, MStruct(domain = dom))
    g = bndfun(x -> [sin(x), cos(x)], MStruct(domain = [0, dom[2]^2]))
    h = compose(f, g)
    @test norm(vec(feval(h, x) - [sin.(x .^ 2) cos.(x .^ 2)]), Inf) < 1e2 * vsm(h) * eps()

    # Compose f(g), when f and g are BNDFUN objects and f is array-valued:
    f = bndfun(x -> [x, x^2], MStruct(domain = dom))
    g = bndfun(x -> sin(x), MStruct(domain = [dom[1], dom[2]^2]))
    h = compose(f, g)
    @test norm(vec(feval(h, x) - [sin.(x) sin.(x .^ 2)]), Inf) < 1e2 * vsm(h) * eps()
end
