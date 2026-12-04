# Port of tests/chebfun3/test_fold_unfold.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/fold_unfold" begin
    m = 5; n = 4; p = 6
    T = rand(m, n, p)
    M1 = unfold(ChebFun3, T, 1) # Mode-1 unfolding of T
    @test all(size(M1) .== (m, n * p))
    T_new = fold(ChebFun3, M1, [m, n, p], 1, [2, 3])
    @test norm(vec(T_new - T)) == 0

    M2 = unfold(ChebFun3, T, 2) # Mode-2 unfolding of T
    @test all(size(M2) .== (n, m * p))
    T_new = fold(ChebFun3, M2, [m, n, p], 2, [1, 3])
    @test norm(vec(T_new - T)) == 0

    M3 = unfold(ChebFun3, T, 3) # Mode-3 unfolding of T
    @test all(size(M3) .== (p, m * n))
    T_new = fold(ChebFun3, M3, [m, n, p], 3, [1, 2])
    @test norm(vec(T_new - T)) == 0
end
