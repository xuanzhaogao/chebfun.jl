# Port of tests/chebfun/test_cell2quasi.m
using ChebfunCore, Chebfun1D, Test

@testset "chebfun/cell2quasi" begin
    # Test that a quasimatrix created from a chebfun and a scalar has the
    # correct domain.
    pref = chebfunpref()

    # See #1344.
    x35 = chebfun(x -> x, [3, 5], pref)
    Q = quasimatrix(Any[x35, 2])
    # (MATLAB subsref Q(:,2).)
    @test all(Q(:, 2).domain .== [3, 5])
end
