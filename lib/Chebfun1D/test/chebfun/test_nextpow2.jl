# Port of tests/chebfun/test_nextpow2.m
# (The MATLAB check for NEXTPOW2 vectorisation in MATLAB < R2010a is skipped;
# numeric nextpow2 is Chebfun's MATLAB-compatible scalar nextpow2, broadcast.)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using ChebfunCore: nextpow2

@testset "chebfun/nextpow2" begin
    # (A MATLAB cell array of constants {c1, c2, ...} is a tuple (c1, c2, ...).)
    pref = chebfunpref()

    # MATLAB's vectorised evaluation of a pointwise op at the points xs: a
    # Vector for a scalar op, an n x m Matrix for an array-valued op.
    function opvals(op, xs)
        local v = map(op, xs)
        if first(v) isa Number
            local T = mapreduce(typeof, promote_type, v)
            return T.(v)
        end
        return permutedims(reduce(hcat, [vec(collect(z)) for z in v]))
    end

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    # Test for scalar-valued chebfuns.
    f = chebfun((1, 3, 4, 7, 9), [-1, -0.5, 0, 0.25, 0.75, 1], pref)
    g = nextpow2(f)
    g_exact = chebfun((0, 2, 2, 3, 4), [-1, -0.5, 0, 0.25, 0.75, 1], pref)
    @test norm(feval(g, x) - feval(g_exact, x), Inf) < vscale(f) * eps()   # pass(1)

    f = chebfun(x -> 4 + 3 * sin(x), [-1, 0, 1], pref)
    g = nextpow2(f, pref)
    g_exact = x -> nextpow2(4 + 3 * sin(x))
    @test norm(feval(g, x) - g_exact.(x), Inf) < 10 * vscale(f) * eps()    # pass(2)

    # Test for array-valued chebfuns.
    f = chebfun([1 3 4 7 9], [-1, 1], pref)
    g = nextpow2(f)
    g_exact = chebfun([0 2 2 3 4], [-1, 1], pref)
    err = feval(g, x) - feval(g_exact, x)
    @test norm(vec(err), Inf) < 10 * vscale(f) * eps()          # pass(3)

    f_op = x -> 4 .+ 3 .* [sin(x), sin(x)]
    f = chebfun(x -> 4 .+ 3 .* [sin(x), sin(x)], [-1, 0, 1], pref)
    g = nextpow2(f, pref)
    g_exact = xs -> nextpow2.(opvals(f_op, xs))
    err = feval(g, x) - g_exact(x)
    @test norm(vec(err), Inf) < 10 * vscale(f) * eps()          # pass(4)
end
