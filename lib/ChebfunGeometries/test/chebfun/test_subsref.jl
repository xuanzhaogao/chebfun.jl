# Port of tests/chebfun/test_subsref.m
#
# MATLAB f(x, ...) -> f(x, ...) (call syntax) or f[x, ...]; MATLAB f{a, b} ->
# subsref(f, "{}", a, b); a general MATLAB subsref(f, S) -> subsref(f, S) with
# S an MStruct with fields type and subs.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random

@testset "chebfun/subsref" begin
    pref = chebfunpref()

    # Generate a few random points in [-1 1] to use as test values.
    seedRNG(7681)
    xr = 2 .* rand(1000) .- 1

    #% Test () syntaxes.
    f = chebfun(x -> sin(x - 0.1))
    @test isequal(feval(f, xr), f(xr))
    @test isequal(feval(f, xr), f[xr])
    @test isequal(feval(f, xr, "left"), f(xr, "left"))
    @test isequal(feval(f, xr, "right"), f(xr, "right"))

    g = chebfun(x -> cos(x + 0.2))
    @testset "compose" begin   # (compose is ported by the arith group)
        @test isequal(compose(g, f), f(g))
    end
    @test isequal(f, f(:))

    err = try
        f("X")
        nothing
    catch ME
        ME
    end
    @test err isa ChebfunError && err.identifier == "CHEBFUN:CHEBFUN:subsref:nonnumeric"

    x_mtx = reshape(xr, 100, 10)
    @test isequal(feval(f, x_mtx), f(x_mtx))
    x_3mtx = reshape(xr, 5, 20, 10)
    @test isequal(feval(f, x_3mtx), f(x_3mtx))
    x_4mtx = reshape(xr, 5, 4, 5, 10)
    @test isequal(feval(f, x_4mtx), f(x_4mtx))
    f.isTransposed = true
    @test isequal(feval(f, xr), f(xr)) && isequal(feval(f, x_4mtx), f(x_4mtx))

    #% Test () syntaxes with an array-valued chebfun.
    f = chebfun(x -> [sin(x - 0.1) cos(x - 0.2)])
    @test isequal(feval(f, xr), f(xr))
    y1 = feval(f, xr)
    y1 = y1[:, 2]
    y2 = f(xr, 2)
    @test isequal(y1, y2)
    x_mtx = reshape(xr, 100, 10)
    @test isequal(feval(f, x_mtx), f(x_mtx))
    x_3mtx = reshape(xr, 5, 20, 10)
    @test isequal(feval(f, x_3mtx), f(x_3mtx))
    x_4mtx = reshape(xr, 5, 4, 5, 10)
    @test isequal(feval(f, x_4mtx), f(x_4mtx))
    f.isTransposed = true
    @test isequal(feval(f, xr), f(xr)) && isequal(feval(f, x_4mtx), f(x_4mtx))

    #% Test {} syntaxes.
    f = chebfun(x -> sin(x - 0.1))
    @test isequal(f, subsref(f, "{}", :))
    @testset "restrict-norm" begin   # (norm is ported by the calculus group)
        err = norm(subsref(f, "{}", -1, -0.1, 0.2, 1) - restrict(f, [-1, -0.1, 0.2, 1]))
        tol = eps()
        @test err < tol
    end

    err = try
        subsref(f, "{}", "X")
        nothing
    catch ME
        ME
    end
    @test err isa ChebfunError && err.identifier == "CHEBFUN:CHEBFUN:subsref:badDomain"

    err = try
        index = MStruct(subs = permutedims(Any[[1, 2], [3, 4]]), type = "{}")
        index.subs = reshape(Any[[1, 2], [3, 4]], 2, 1)   # (a column cell)
        subsref(f, index)
        nothing
    catch ME
        ME
    end
    @test err isa ChebfunError && err.identifier == "CHEBFUN:CHEBFUN:subsref:dimensions"

    err = try
        index = MStruct(subs = Any[], type = "[]")
        subsref(f, index)
        nothing
    catch ME
        ME
    end
    @test err isa ChebfunError && err.identifier == "CHEBFUN:CHEBFUN:subsref:unexpectedType"

    #% Test {} syntaxes with an array-valued chebfun.
    f = chebfun(x -> [sin(x - 0.1) cos(x - 0.2)])
    @testset "restrict-norm array" begin   # (norm is ported by the calculus group)
        err = norm(subsref(f, "{}", -1, -0.1, 0.2, 1) - restrict(f, [-1, -0.1, 0.2, 1]), Inf)
        tol = eps()
        @test err < 5 * tol
    end

    # Test that we get an empty chebfun back when we exceed the index
    f = chebfun(x -> cos(x))
    g = f[:, 2:end]
    @test isempty(g)

    # Tests 24-32 compose a chebfun with chebfun2, chebfun3, spherefun and
    # diskfun objects; they run once those components are ported.
    if isdefined(ChebfunMultivariate, :chebfun2) && isdefined(ChebfunMultivariate, :chebfun3) &&
       isdefined(ChebfunGeometries, :spherefun) && isdefined(ChebfunGeometries, :diskfun)
        tol = eps()
        # Test that g(f) with g = chebfun and f = chebfun2 works.
        f = ChebfunMultivariate.chebfun2((x, y) -> x + y)
        g = chebfun(t -> t, [-2, 2])
        h = g(f)
        @test norm(h - f) < 10 * tol
        @test isequal(h, compose(f, g))

        # Test that g(f) with g = chebfun and f = chebfun3 works.
        f = ChebfunMultivariate.chebfun3((x, y, z) -> x + y + z)
        g = chebfun(t -> t, [-3.1, 3.1])
        h = g(f)
        @test norm(h - f) < 100 * tol
        @test isequal(h, compose(f, g))

        # Test that g(f) works if g has several columns:
        f = ChebfunMultivariate.chebfun3((x, y, z) -> x + y + z)
        G = chebfun(t -> [t, t^2], [-3.1, 3.1])
        H = G(f)
        H_true = ChebfunMultivariate.chebfun3v((x, y, z) -> x + y + z, (x, y, z) -> (x + y + z)^2)
        @test norm(H - H_true) < 100 * tol

        # Test g(f) with g = chebfun (1 column) and f a spherefun:
        f = ChebfunGeometries.spherefun((x, y, z) -> x)
        g = chebfun(t -> t^2, [-2, 2])
        h_true = ChebfunGeometries.spherefun((x, y, z) -> x^2)
        h = g(f)
        @test norm(h - h_true) < tol

        # Test g(f) with g = chebfun (3 columns) and f a spherefun:
        f = ChebfunGeometries.spherefun((x, y, z) -> x)
        g = chebfun(t -> [t, t^2, t^3], [-2, 2])
        h_true = ChebfunGeometries.spherefunv((x, y, z) -> x, (x, y, z) -> x^2, (x, y, z) -> x^3)
        h = g(f)
        @test norm(h - h_true) < tol

        # Test g(f) with a diskfun f and a chebfun g:
        f = ChebfunGeometries.diskfun((x, y) -> x)
        g = chebfun(t -> t^2)
        h_true = ChebfunGeometries.diskfun((x, y) -> x^2)
        h = g(f)
        @test norm(h - h_true) < tol
        G = chebfun(t -> [t^2, exp(t)])
        H_true = ChebfunGeometries.diskfunv((x, y) -> x^2, (x, y) -> exp(x))
        H = G(f)
        @test norm(H - H_true) < tol
    end
end
