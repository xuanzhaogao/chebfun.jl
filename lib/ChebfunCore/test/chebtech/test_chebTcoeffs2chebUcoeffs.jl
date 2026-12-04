# Port of tests/chebtech/test_chebTcoeffs2chebUcoeffs.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: chebTcoeffs2chebUcoeffs, mnorm

@testset "chebtech/chebTcoeffs2chebUcoeffs" begin
    # Check empty input.
    @test isempty(chebTcoeffs2chebUcoeffs(Float64[]))

    # Check a column vector input.
    cT = [1.875; 1.75; 1.0; 0.25; 0.125]   # 1 + x + x^2 + x^3 + x^4.
    cU = chebTcoeffs2chebUcoeffs(cT)
    cU_exact = [1.375; 0.75; 0.4375; 0.125; 0.0625]
    err = mnorm(cU - cU_exact, Inf)
    tol = 10 * eps()
    @test err < tol

    # Check a matrix input.
    cT = Matrix(1.0I, 5, 5)
    cU = chebTcoeffs2chebUcoeffs(cT)  # Generates recurrence matrix.
    cU_exact = diagm(0 => 0.5 * ones(5)) + diagm(2 => -0.5 * ones(3))
    cU_exact[1, 1] = 1
    err = mnorm(vec(cU) - vec(cU_exact), Inf)
    tol = 10 * eps()
    @test err < tol
end
