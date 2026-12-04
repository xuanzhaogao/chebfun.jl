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

@testset "Jacobi grid intervals" begin
    rec = QuadratureOptions(method=:rec)
    grid = JacobiGrid(0.5, 0.5)
    x, w = quadrature(grid, 5; options=rec)
    prior = chebfunpref()
    try
        chebfunpref_setDefaults("domain", [-2.0, 2.0])
        @test quadrature(grid, 5; options=rec) == (x, w)
        a = nextfloat(0.5)
        @test quadrature(JacobiGrid(a, a), 5) == (x, w)
        @test all(t -> -1 < t < 1, x)
        @test abs(sum(w) - pi / 2) < 1e-14
        # R2025a's compatibility entry point observes the preferred domain.
        xl, wl = jacpts(5, 0.5, 0.5, "REC"; nargout=2)
        @test abs(xl[1] + sqrt(3.0)) < 1e-14 && abs(sum(wl) + pi / 2) < 1e-14
    finally
        chebfunpref_setDefaults(prior)
    end

    lo = big"1e20"
    for (n, a, b) in ((42, 0.2, 0.2), (100, 0.25, 0.75))
        @testset "$(n) nodes, exponents $(a), $(b)" begin
            x, w = @inferred quadrature(JacobiGrid(a, b, (lo, lo + 1)), n)
            xr, wr = quadrature(JacobiGrid(a, b), n; options=QuadratureOptions(method=:default))
            @test x isa Vector{BigFloat} && w isa Vector{BigFloat}
            @test all(t -> lo < t < lo + 1, x) && allunique(x) && issorted(x)
            @test maximum(abs, x .- (lo .+ (BigFloat.(xr) .+ 1) ./ 2)) < 1e-14
            @test maximum(abs, w .- big"0.5"^(BigFloat(a) + BigFloat(b) + 1) .* wr) < 1e-14
        end
    end
end

@testset "Point-rule worker inference" begin
    core = ChebfunCore
    interval = (-1.0, 1.0)
    auto = QuadratureOptions().method
    @test (@inferred core._legpts_rule(256, interval, auto, 2)) isa NTuple{4,Vector{Float64}}
    @test (@inferred core._jacpts_rule(256, 0.25, 0.75, interval, auto, false, 1)) isa NTuple{3,Vector{Float64}}
    @test (@inferred core._jacpts_asy(256, 0.25, 0.75, 1)) isa NTuple{3,Vector{Float64}}
    @test (@inferred core._lagpts_rule(64, (0.0, Inf), "default", 0.0)) isa NTuple{3,Vector{Float64}}
    @test (@inferred core._hermpts_rule(64, "default", false)) isa NTuple{3,Vector{Float64}}
    @test (@inferred core._hermpts_rule(64, Val(:lag), false)) isa Tuple{Vector{Float64},Vector{Float64},Matrix{Float64}}
end

@testset "Delegated Jacobi execution policy" begin
    serial = ExecutionOptions(threading=:serial)
    @test radaupts(32769; nargout=3, execution=serial) == radaupts(32769; nargout=3)
    @test lobpts(32770, 0.25, 0.4; nargout=3, execution=serial) == lobpts(32770, 0.25, 0.4; nargout=3)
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
