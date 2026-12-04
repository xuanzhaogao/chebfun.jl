# Port of tests/chebfun/test_changeTech.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra

@testset "chebfun/changeTech" begin
    pref = chebfunpref()
    tol = 1e-14

    #% CHEBTECH TO TRIGTECH.
    f = chebfun(x -> cos(x), [0, 2 * pi])
    g = changeTech(f, TrigTech)
    @test get(g.funs[1], "tech") === TrigTech
    @testset "norm" begin   # (norm and minus are ported by other groups)
        @test norm(f - g, Inf) < tol
    end

    #% TRIGTECH TO CHEBTECH.
    f = chebfun(x -> cos(x), [0, 2 * pi], "trig")
    tech = pref.tech
    g = changeTech(f, tech)
    @test get(g.funs[1], "tech") === tech
    @testset "norm" begin
        @test norm(f - g, Inf) < tol
    end
end
