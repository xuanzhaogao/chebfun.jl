# Port of tests/chebfun/test_horzcat.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra, Random
using ChebfunCore: vscale, isPeriodicTech

@testset "chebfun/horzcat" begin
    pref = chebfunpref()
    vs(f) = maximum(vscale(f))
    numel(F) = F isa Quasimatrix ? length(F.columns) : 1

    # Generate a few random points in [-1 1] to use as test values.
    seedRNG(7681)
    xr = 2 .* rand(1000) .- 1

    f = chebfun(sin, [-1, 0, 1])
    g = chebfun(cos, [-1, 0.5, 1])
    h = chebfun(exp, [-1, -0.5, 0, 0.5, 1])

    Q = [1 f]
    Q_exact = x -> hcat(ones(size(x)), sin.(x))
    err = feval(Q, xr) - Q_exact(xr)
    @test numel(f) == 1 && norm(vec(err), Inf) < 10 * vs(Q) * eps()

    Q = [f f]
    Q_exact = x -> hcat(sin.(x), sin.(x))
    err = feval(Q, xr) - Q_exact(xr)
    @test numel(f) == 1 && norm(vec(err), Inf) < 10 * vs(Q) * eps()

    Q = [f g]
    Q_exact = x -> hcat(sin.(x), cos.(x))
    err = feval(Q, xr) - Q_exact(xr)
    @test numel(Q) == 2 && norm(vec(err), Inf) < 10 * vs(Q) * eps()

    Q = [f g h]
    Q_exact = x -> hcat(sin.(x), cos.(x), exp.(x))
    err = feval(Q, xr) - Q_exact(xr)
    @test numel(Q) == 3 && norm(vec(err), Inf) < 10 * vs(Q) * eps()

    # These functions have the same breakpoints, so we should get an
    # array-valued CHEBFUN instead of a quasimatrix.
    Q = [f f]
    Q = [Q f]
    Q_exact = x -> hcat(sin.(x), sin.(x), sin.(x))
    err = feval(Q, xr) - Q_exact(xr)
    @test numel(Q) == 1 && norm(vec(err), Inf) < 10 * vs(Q) * eps()

    # Test trigfuns and chebfun horzcat:
    f = chebfun(x -> cos(pi * x), "trig")
    g = chebfun("x")
    h = [f g]
    @test numel(h) == 2 && numel([h h]) == 4
    @test isPeriodicTech(h(:, 1))
    @test !isPeriodicTech(h(:, 2))

    # #1234 (horizontal concatenation of row CHEBFUNs gives a CHEBMATRIX,
    # ported with the chebop component).
    if isdefined(ChebfunOperators, :chebmatrix)
        x = chebfun("x", pref)
        f = [transpose(x) [0 0]]
        @test f isa ChebfunOperators.ChebMatrix && all(size(f.blocks) .== (1, 3))
    end
end
