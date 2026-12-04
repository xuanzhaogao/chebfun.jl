# Port of tests/chebmatrix/test_changeTech.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebmatrix/changeTech" begin
    pref = chebfunpref()
    tol = 1e-14

    #% CHEBTECH TO TRIGTECH.
    f1 = chebfun(x -> cos(x), [0, 2 * pi])
    f2 = chebfun(x -> sin(x), [0, 2 * pi])
    F = [f1; f2]
    G = changeTech(F, TrigTech)
    @test get(G[1].funs[1], "tech") === TrigTech
    @test get(G[2].funs[1], "tech") === TrigTech
    @test norm(F[1] - G[1], Inf) < tol
    @test norm(F[2] - G[2], Inf) < tol

    #% TRIGTECH TO CHEBTECH.
    f1 = chebfun(x -> cos(x), [0, 2 * pi], "trig")
    f2 = chebfun(x -> sin(x), [0, 2 * pi], "trig")
    F = [f1; f2]
    tech = pref.tech
    G = changeTech(F, tech)
    @test get(G[1].funs[1], "tech") === tech
    @test get(G[2].funs[1], "tech") === tech
    @test norm(F[1] - G[1], Inf) < tol
    @test norm(F[2] - G[2], Inf) < tol

    #% TEST WITH MIXED OBJECTS.
    f1 = 1
    f2 = chebfun(x -> cos(10 * x), [0, 2 * pi], "trig")
    f3 = chebfun(x -> sin(10 * x), [0, 2 * pi])
    F = [f1; f2; f3]
    G = changeTech(F, TrigTech)
    # A scalar must stay a scalar:
    @test G[1] isa Number
    @test isequal(G[1], 1)
    # F{2} was already of the right tech, so we didn't do anything:
    @test norm(F[2] - G[2], Inf) == 0
    # F{3} should have been converted:
    @test get(G[3].funs[1], "tech") === TrigTech
    @test norm(F[3] - G[3], Inf) < tol
end
