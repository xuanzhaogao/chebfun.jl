# Port of tests/spherefun/test_vertcat.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefun/vertcat" begin
    f = spherefun((x, y, z) -> cos(x))
    F = [f; f; f]   # check that this works
    @test iszero(F[1] - f)
    f = spherefun((x, y, z) -> cos(x))
    ok = try
        F = [f; f]
        false
    catch
        true
    end
    @test ok
end
