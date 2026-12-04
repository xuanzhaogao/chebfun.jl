# Port of tests/chebop/test_system3.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/system3" begin
    pref = cheboppref()

    N = chebop((x, u, v) -> [diff(u, 2) + sin(v); cos(u) + diff(v, 2)])
    N.lbc = (u, v) -> [u - 2; v - 1]
    N.rbc = (u, v) -> [u - 2; v + 1]
    u, v, info1 = solvebvp(N, [0; 0], pref; nargout = 3)

    @test abs(feval(v, 0.2) - -0.371250985730553) < 1e-8
end
