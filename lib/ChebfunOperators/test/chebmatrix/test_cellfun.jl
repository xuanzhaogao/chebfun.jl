# Port of tests/chebmatrix/test_cellfun.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra, Random

@testset "chebmatrix/cellfun" begin
    pref = chebfunpref()
    seedRNG(666)

    #% Test that a UniformOutput defaults to false:
    R1 = rand(5, 4)
    A = chebmatrix(R1)
    nA = cellfun(norm, A)
    @test nA isa ChebMatrix && all(size(nA) .== size(A)) &&
          (norm(Float64.(A.blocks) - abs.(R1)) == 0)

    #% Test that a UniformOutput works:
    nA = cellfun(norm, A, "UniformOutput", true)
    @test nA isa AbstractArray{<:Number} && all(size(nA) .== size(A)) && (norm(nA - abs.(R1)) == 0)

    #% Test that a function of two variables:
    R2 = rand(5, 4)
    B = chebmatrix(R2)
    # (MATLAB's @times on doubles is Julia's .*)
    AB = cellfun((a, b) -> a .* b, A, B)
    @test AB isa ChebMatrix && all(size(AB) .== size(A)) &&
          (norm(Float64.(AB.blocks) - R1 .* R2) == 0)

    # The same block count with a different shape is also invalid.
    unequal = ChebfunError("MATLAB:cellfun:UnequalSize",
                           "All of the input arguments must be of the same size and shape.")
    @test_throws unequal cellfun(+, chebmatrix([1 2]), chebmatrix([3; 4]), "UniformOutput", true)

    #% Test that a function of two variables with uniform output:
    A = chebmatrix(chebfun(R1))
    B = chebmatrix(chebfun(R2))
    I = cellfun((x, y) -> sqrt(sum(x .* y)), A, B, "UniformOutput", true)
    # Compute the correct answer in a non-slick way to compare against:
    corr = zeros(1, 4)
    for colCounter in 1:size(A, 2)
        corr[colCounter] = sqrt(sum(A[colCounter] .* B[colCounter]))
    end
    @test I isa AbstractArray{<:Number} && all(size(I) .== size(A)) && (norm(I - corr) == 0)
end
