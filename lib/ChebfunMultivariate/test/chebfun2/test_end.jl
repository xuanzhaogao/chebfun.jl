using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_end.m
@testset "chebfun2/end" begin
    pref = chebfunpref()
    # See #2282.
    u = chebfun2((x, y) -> x + y, [0, 2, 0, 3], pref)
    @test abs(u[end, end] - u(2, 3)) < 1e-14
    x = chebfun("x", [0, 2])
    f = x' + 3
    @test norm(u[:, end] - f) < 1e-14
    y = chebfun("x", [0, 3])
    g = 2 + y
    @test norm(u[end, :] - g) < 1e-14
end
