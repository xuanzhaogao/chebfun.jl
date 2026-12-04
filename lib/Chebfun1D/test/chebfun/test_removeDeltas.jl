# Port of tests/chebfun/test_removeDeltas.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra

@testset "chebfun/removeDeltas" begin
    # Get preferences:
    pref = chebfunpref()

    # Test that the deltas are removed.
    x = chebfun(x -> x, [0, 1], pref)
    f = dirac(x - 0.2) + diff(dirac(x - 1), 2)
    thenorm = norm(removeDeltas(f), Inf)  # Is infinite if deltas are present.
    @test thenorm < Inf

    # Test that pointValues are changed.
    f = dirac(x)
    val = feval(removeDeltas(f), 0)
    @test val == 0

    # Test that removeDeltas is the identity for classicfuns.
    f = sin(x)
    g = removeDeltas(f)
    @test isequal(f, g)
end
