using ChebfunCore, Test, FFTW, LinearAlgebra
using SpecialFunctions: beta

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

@testset "Jacobi exponents near the integrability boundary" begin
    setprecision(BigFloat, 256) do
        a = big"-0.99999999999999999999"
        single_mass = big(2)^(a + 1) / (a + 1)
        symmetric_mass = big(2)^(2a + 1) * beta(a + 1, a + 1)
        cases = ((a, zero(a), single_mass), (zero(a), a, single_mass), (a, a, symmetric_mass))
        for n in (2, 100), (alpha, beta_exponent, mass) in cases
            x, w = @inferred quadrature(JacobiGrid(alpha, beta_exponent), n)
            @test issorted(x) && allunique(x) && all(t -> -1 < t < 1, x)
            @test all(isfinite, w) && all(>(0), w)
            @test abs(sum(w) / mass - 1) < big"1e-40"
        end
        for a in (BigFloat(nextfloat(-1.0)), nextfloat(big(-1.0)))
            mass = big(2)^(a + 1) / (a + 1)
            for (alpha, beta_exponent) in ((a, zero(a)), (zero(a), a))
                x, w = @inferred quadrature(JacobiGrid(alpha, beta_exponent), 2)
                @test -1 <= x[1] < x[2] <= 1
                @test all(isfinite, w) && all(>(0), w)
                @test abs(sum(w) / mass - 1) <= 8eps(BigFloat)
                @test all(t -> precision(t) == precision(BigFloat), x)
                @test all(t -> precision(t) == precision(BigFloat), w)
            end
        end
        a64 = nextfloat(-1.0)
        mass64 = big(2)^(BigFloat(a64) + 1) / (BigFloat(a64) + 1)
        x, w = @inferred quadrature(JacobiGrid(a64, 0.0), 2)
        @test -1 <= x[1] < x[2] <= 1
        @test all(isfinite, w) && all(>(0), w)
        @test abs(sum(w) / mass64 - 1) <= 8eps()
    end
end

@testset "Jacobi endpoint selection and singleton" begin
    for T in (Float64, BigFloat)
        a = nextfloat(T(-1))
        b = nextfloat(T(-1), 4)
        x, w = @inferred quadrature(JacobiGrid(a, b), 1)
        @test abs(only(x) - T(3) / 5) <= eps(T)
        mass = T(2)^((a + 1) + (b + 1) - 1) * beta(a + 1, b + 1)
        @test abs(only(w) / mass - 1) <= 8eps(T)
    end

    a = nextfloat(-1.0)
    gw = QuadratureOptions(method=:gw)
    x, w = @inferred quadrature(JacobiGrid(a, 12.0), 20; options=gw)
    # The explicit method retains the legacy Golub–Welsch result.
    xref, wref = jacpts(20, a, 12.0, "GW"; nargout=2)
    @test (x, w) == (xref, wref)
    @test all(>(0), diff(x)) && all(isfinite, w) && all(>(0), w)
    @test abs(sum(w) / (2^(a + 13) * beta(a + 1, 13.0)) - 1) < 1e-12

    # These interior, ordered standard rules remain on the recurrence.
    for (a, b) in ((-1 + 2.0^-45, 0.5), (-1 + 2.0^-45, -1 + 2.0^-40),
                   (-1 + 2.0^-48, 0.5))
        x, w = @inferred quadrature(JacobiGrid(a, b), 2)
        @test -1 < x[1] < x[2] < 1 && all(isfinite, w) && all(>(0), w)
        @test (x, w) == jacpts(2, a, b; nargout=2)
    end

    if Threads.nthreads() > 1
        bits = precision(BigFloat)
        grids = (JacobiGrid(nextfloat(BigFloat(-1; precision=bits + 32)), BigFloat(0)),
                 JacobiGrid(BigFloat(0), nextfloat(BigFloat(-1; precision=bits + 64))))
        serial = map(grid -> quadrature(grid, 32), grids)
        tasks = map(grid -> Threads.@spawn(quadrature(grid, 32)), grids)
        @test fetch.(tasks) == serial
        @test precision(one(BigFloat) / 3) == bits
    end
end

@testset "Qualified Jacobi calling conventions" begin
    core = ChebfunCore
    @test core._jacpts_rec_main(8, 0.25, 0.75, true) ==
          core._jacpts_rec_main(8, 0.25, 0.75, true, sqrt(eps()) / 1000)
    t = [1.1, 1.0, 0.9]
    evaluate(idx, flag) = core._jacpts_feval_asy1(42, 0.25, 0.75, t, idx, flag)
    @test evaluate([1, 2], true) == evaluate(1:2, true)
    @test evaluate(2, false) == evaluate(2:2, false)
    @test evaluate([1, 3], true) == evaluate(1:2:3, true)
    @test evaluate(reshape([3, 1], 1, 2), false) == evaluate([3, 1], false)
    @test evaluate([true, false, true], false) == evaluate([1, 3], false)
end

@testset "Point-rule worker inference" begin
    core = ChebfunCore
    interval = (-1.0, 1.0)
    auto = QuadratureOptions().method
    execution = ExecutionOptions()
    @test (@inferred core._chebpts_outputs(ChebTech1, 17, interval, Val(4))) isa NTuple{4,Vector{Float64}}
    @test (@inferred core._legpts_rule(256, interval, auto, 2)) isa NTuple{4,Vector{Float64}}
    @test (@inferred core._jacpts_rule(256, 0.25, 0.75, interval, auto, false, 1)) isa NTuple{3,Vector{Float64}}
    @test (@inferred core._jacpts_asy(256, 0.25, 0.75, 1)) isa NTuple{3,Vector{Float64}}
    @test (@inferred core._lagpts_rule(64, (0.0, Inf), "default", 0.0)) isa NTuple{3,Vector{Float64}}
    @test (@inferred core._hermpts_rule(64, "default", false)) isa NTuple{3,Vector{Float64}}
    @test (@inferred core._hermpts_rule(64, Val(:lag), false)) isa Tuple{Vector{Float64},Vector{Float64},Matrix{Float64}}
    @test (@inferred core._radaupts_rule(42, 0.25, 0.75, execution)) isa NTuple{3,Vector{Float64}}
    @test (@inferred core._lobpts_rule(42, 0.25, 0.75, execution)) isa NTuple{3,Vector{Float64}}
    real_rule = NTuple{4,Vector{Float64}}
    complex_angles = Tuple{Vector{Float64},Vector{Float64},Vector{Float64},Vector{ComplexF64}}
    @test (@inferred complex_angles core._ultrapts_rule(42, 0.3, [-1.0, 1.0], "default", false, 4)) isa real_rule
    @test (@inferred real_rule core._ultrapts_rule(42, 0.0, [1.0, 3.0], "default", false, 4)) isa complex_angles
    x, _, _, t = ultrapts(42, 0.0, [1.0, 3.0]; nargout=4)
    @test t == core.macos(x) && all(>(0), imag.(t))
end

@testset "Delegated Jacobi execution policy" begin
    serial = ExecutionOptions(threading=:serial)
    @test radaupts(32769; nargout=3, execution=serial) == radaupts(32769; nargout=3)
    @test lobpts(32770, 0.25, 0.4; nargout=3, execution=serial) == lobpts(32770, 0.25, 0.4; nargout=3)
end

@testset "Second-kind quadrature compatibility domain" begin
    prior = chebfunpref()
    try
        domain = [-1 + 0.1im, 1 + 0.1im]
        chebfunpref_setDefaults("domain", domain)
        points = chebpts(5, domain, 2)[2:4]
        @test radaupts(4, 0.5, -0.5)[2:end] == points
        @test lobpts(5, -0.5, -0.5)[2:4] == points
        @test ultrapts(3, 1.0) == points
        alpha = ((Int64(1) << 54) + 1) // (Int64(1) << 55)
        @test radaupts(4, alpha, -1//2)[2:end] == points
        @test lobpts(5, alpha - 1, -1//2)[2:4] == points

        chebfunpref_setDefaults("domain", [-2.0, 2.0])
        x = ultrapts(3, 1)
        x4, _, _, t = ultrapts(3, 1; nargout=4)
        @test x == x4
        @test maximum(abs, x .- [-sqrt(2.0), 0.0, sqrt(2.0)]) < 4eps()
        h = acosh(sqrt(2.0))
        @test t isa Vector{ComplexF64}
        @test maximum(abs, t .- [pi - im * h, pi / 2, im * h]) < 4eps()
    finally
        chebfunpref_setDefaults(prior)
    end
end

@testset "Chebyshev collocation with BigInt counts" begin
    core = ChebfunCore
    n = big(5)
    for (T, diffmat) in ((ChebTech1, core.chebcolloc1_diffmat), (ChebTech2, core.chebcolloc2_diffmat))
        x, w, t = chebpts(T, n), core.barywts(T, n), core.angles(T, n)
        D = diffmat(n)
        @test D isa Matrix{BigFloat} && size(D) == (5, 5)
        @test isequal(D, core.chebcolloc_baryDiffMat(x, w, 1, t))
    end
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
        mass = n == 0 ? 0 : 2
        exact_mass = sum(BigFloat, q; init=BigFloat(0))
        ku = max(n - 1, 0) * (eps() / 2)
        # Check FFT weight error separately and bound any sum tree by γₙ₋₁ times the positive weight mass.
        @test all(>=(0), q) && abs(exact_mass - mass) <= 4eps() &&
              abs(sum(q) - exact_mass) <= (ku / (1 - ku)) * exact_mass
    end
end
