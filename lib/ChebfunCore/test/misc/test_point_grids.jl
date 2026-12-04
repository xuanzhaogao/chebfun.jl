using ChebfunCore, Test, FFTW, LinearAlgebra

@testset "Typed point grids" begin
    for grid in (ChebyshevGrid{1}((0.0, 3.0)), ChebyshevGrid{2}((0.0, 3.0)),
                 LegendreGrid((0.0, 3.0)), JacobiGrid(0.25, 0.75, (0.0, 3.0)))
        x, w = @inferred quadrature(grid, 42)
        @test x == @inferred nodes(grid, 42)
        @test issorted(x) && length(x) == length(w) == 42
        v = @inferred barycentric_weights(grid, 42)
        @test maximum(abs, v) == 1
        @test all(<(0), v[2:2:end] .* v[1:2:end])
    end
    @test (@inferred angles(LegendreGrid(), 42)) == legpts(42; nargout=4)[4]
    @test (@inferred differentiation_matrix(ChebyshevGrid{2}(), 17)) == diffmat(17)
    @test (@inferred nodes(ChebyshevGrid{1}((0f0, 1f0)), 17)) isa Vector{Float32}

    grid = JacobiGrid(0.25, 0.75)
    serial = ExecutionOptions(threading=:serial)
    asy = QuadratureOptions(method=:asy)
    fft_threads() = ChebfunCore._fft_matlab_batching() ? nothing : FFTW.get_num_threads()
    fft_before, blas_before = fft_threads(), BLAS.get_num_threads()
    expected = @inferred quadrature(grid, 32768; options=asy, execution=serial)
    @test expected == quadrature(grid, 32768; options=asy)
    @test expected == jacpts(32768, 0.25, 0.75, "ASY"; nargout=2, execution=serial)
    prior = set_threading!(false)
    try
        @test ChebfunCore._execution_budget(ExecutionOptions()) == 1
        @test expected == quadrature(grid, 32768; options=asy)
    finally
        set_threading!(prior)
    end
    @test fft_threads() == fft_before
    @test BLAS.get_num_threads() == blas_before
end

@testset "Fused Chebyshev quadrature and first derivatives" begin
    for T in (ChebTech1, ChebTech2), n in (0, 1, 2, 3, 16, 17, 1024)
        core = ChebfunCore
        x = core._chebpts_nodes(T, n)
        w = core.barywts(T, n)
        t = core.angles(T, n)
        D = @inferred core._chebcolloc_first_derivative(w, t)
        @test isequal(D, core.chebcolloc_baryDiffMat(x, w, 1, t))
        _, q = chebpts(n, T === ChebTech1 ? 1 : 2; nargout=2)
        @test q == core.quadwts(T, n)
        @test abs(sum(q) - (n == 0 ? 0 : 2)) <= 4eps()
    end
end
