# Port of tests/chebmatrix/test_constructor.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra, Random

@testset "chebmatrix/constructor" begin
    pref = chebfunpref()

    # Test construction from a matrix of values;
    seedRNG(42)
    r = rand(2, 2)
    A = chebmatrix(r)
    B = chebmatrix(Matrix{Any}(r))   # (MATLAB num2cell(r))
    @test norm(A - B) < 1e-14

    # This shouldn't work:
    ok = false
    try
        C = chebmatrix(Any[r])
    catch ME
        ok = ME isa ChebfunError && ME.identifier == "CHEBFUN:CHEBMATRIX:input:nonscalarcell"
    end
    @test ok

    x = chebfun("x")
    f = [sin(x) cos(x)]

    # This shouldn't work:
    ok = false
    try
        D = chebmatrix(Any[f])
    catch ME
        ok = ME isa ChebfunError && ME.identifier == "CHEBFUN:CHEBMATRIX:input:arraychebfun"
    end
    @test ok

    # Chebmatrix with num2cell the inputs:
    E = chebmatrix(f)
    @test length(E.blocks) == 2
end
