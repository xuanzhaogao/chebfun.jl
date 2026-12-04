# Port of tests/linop/test_discretization.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra
using SparseArrays: SparseMatrixCSC, sparse, sparsevec, spdiagm

@testset "linop/discretization" begin
    # TODO: Tests 2,3,5 assume a chebcolloc2 discretization.
    pref = cheboppref()
    pref.discretization = chebcolloc2

    #% Building blocks
    dom = [-2, 2]
    I = chebmatrix(operatorBlock_eye(dom))
    D = chebmatrix(operatorBlock_diff(dom))
    u = chebfun("x.^2", dom)
    U = chebmatrix(operatorBlock_mult(u))

    D55 = [-2.750000000000000 3.414213562373094 -1.000000000000000 0.585786437626905 -0.250000000000000
           -0.853553390593274 0.353553390593274 0.707106781186548 -0.353553390593274 0.146446609406726
           0.250000000000000 -0.707106781186548 0 0.707106781186548 -0.250000000000000
           -0.146446609406726 0.353553390593274 -0.707106781186548 -0.353553390593274 0.853553390593274
           0.250000000000000 -0.585786437626905 1.000000000000000 -3.414213562373094 2.750000000000000]

    err = zeros(5)

    #% Collocation discretizations
    err[1] = opnorm(matrix(I, 5, pref) - Matrix(1.0LinearAlgebra.I, 5, 5))
    err[2] = opnorm(matrix(D, 5, pref) - D55)
    xx = chebpts(5, dom)
    err[3] = opnorm(matrix(U, 5, pref) - diagm(0 => u(xx)))

    #% Building blocks
    dom = [-2, 1, 1.5, 2]
    I = chebmatrix(operatorBlock_eye(dom))
    u = chebfun("x.^2", dom)
    U = chebmatrix(operatorBlock_mult(u))
    n = [5, 5, 5]

    x = chebpts(n, dom, 2)
    y = chebpts(n, dom, 1)
    P55 = Vector{Any}(undef, 3)
    for k in 1:3
        idx = (k - 1) * 5 .+ (1:5)
        P55[k] = barymat(y[idx], x[idx])
    end

    #% Collocation discretizations
    err[4] = opnorm(matrix(I, n, pref) - Matrix(1.0LinearAlgebra.I, sum(n), sum(n)))
    xx = chebpts(n, dom)
    err[5] = opnorm(matrix(U, n, pref) - diagm(0 => u(xx)))
    @test all(err .< 1e-9)
end

@testset "linop/ChebColloc composition with NaN" begin
    disc = chebcolloc2(chebmatrix(operatorBlock_eye([-1, 1])), [5])
    @test compose(disc, x -> NaN) == ones(5, 5)
end

@testset "linop/UltraS solve with Int16 sparse indices" begin
    disc = ultraS()
    A = convert(SparseMatrixCSC{Float64,Int16}, spdiagm(0 => [2.0, 3.0]))
    b = [2.0, 9.0]
    @test mldivide(disc, A, b) == ([1.0, 3.0], disc)
end

@testset "linop/UltraS solve with sparse right-hand sides" begin
    disc = ultraS()
    A = spdiagm(0 => [2.0, 3.0])
    @test mldivide(disc, A, sparsevec([2.0, 3.0])) == ([1.0, 1.0], disc)
    @test mldivide(disc, A, sparse([2.0 0.0; 3.0 6.0])) == ([1.0 0.0; 1.0 2.0], disc)
end
