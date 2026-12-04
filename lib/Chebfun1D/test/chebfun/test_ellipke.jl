# Port of tests/chebfun/test_ellipke.m
# (MATLAB [K, E] = ellipke(...) is `K, E = ellipke(...; nargout = 2)`.  The
# reference values use MATLAB's built-in numeric ellipke, which is Chebfun's
# `mellipke(m)` returning (K, E).)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using Chebfun1D: ellipke, mellipke
using ChebfunCore: normest

@testset "chebfun/ellipke" begin
    pref = chebfunpref()

    myellipke(m) = mellipke(m)[2]

    dom = collect(-1:0.5:1)

    ## 1 output:
    # Linear scalar:
    m = chebfun(m -> m, [0, 0.99], pref)     # (MATLAB: chebfun('m', [0 .99], pref))
    K1 = ellipke(m)
    K2 = chebfun(m -> mellipke(m)[1], [0, 0.99], pref)
    @test normest(K1 - K2) < 1e2 * eps() * vscale(K1)           # pass(1)

    # Array-valued composition:
    f = chebfun(x -> 0.05 .+ abs.(0.9 .* [sin(pi * x), cos(pi * x)]), dom)
    K1 = ellipke(f)
    F = m -> mellipke(0.05 .+ abs.(0.9 .* [sin(pi * m), cos(pi * m)]))[1]
    K2 = chebfun(x -> F(x), dom, pref)
    @test normest(K1 - K2) < 1e3 * eps() * vscale(K1)           # pass(2)

    ## 2 outputs:
    # Linear scalar:
    m = chebfun(m -> m, [0, 0.99], pref)
    K1, E1 = ellipke(m; nargout = 2)
    E2 = chebfun(m -> myellipke(m), [0, 0.99], pref)
    err = normest(E1 - E2)
    tol = 10 * eps() * vscale(E1)
    @test err < tol                                             # pass(3)

    # Array-valued composition:
    f = chebfun(x -> 0.05 .+ abs.(0.9 .* [sin(pi * x), cos(pi * x)]), dom)
    K1, E1 = ellipke(f; nargout = 2)
    F = m -> myellipke(0.05 .+ abs.(0.9 .* [sin(pi * m), cos(pi * m)]))
    E2 = chebfun(x -> F(x), dom, pref)
    @test normest(E1 - E2) < 1e3 * eps() * vscale(E1)           # pass(4)
end
