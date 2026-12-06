function test_native_series(F, ::Type{T}) where {T}
    R = real(T)
    x = R[-1, -0.25, 0, 0.75, 1]
    c = T[1, 2, -1]
    T <: Complex && (c[2] += im)
    expected = c[1] .+ c[2] .* x .+ c[3] .* (2 .* x.^2 .- 1)
    f = @inferred from_coefficients(F, c)
    @test (@inferred f(x)) ≈ expected rtol=16eps(R)
    @test (@inferred f(x[2])) ≈ expected[2] rtol=16eps(R)
    @test (@inferred f(1)) isa T
    @test (@inferred f(Complex{R}(0, 0.5))) isa Complex{R}
    @test (@inferred evaluate!(similar(c, length(x)), f, x)) == f(x)
    @test (@inferred coefficients(f)) == c
    @test eltype(f) === T
    @test ncoefficients(f) == length(f) == 3
    @test ncomponents(f) == 1
    @test vscale(f) isa R
    @test f.ishappy && f.epslevel === nothing
    @test occursin(string(nameof(F)), sprint(show, f))
    @test occursin(string(T), sprint(show, MIME"text/plain"(), f))

    samples = @inferred samplevalues(f)
    g = @inferred from_values(F, samples)
    @test g(x) ≈ expected rtol=24eps(R)
    @test coefficients(g) ≈ c rtol=24eps(R)
    @test samplevalues(g) ≈ samples rtol=24eps(R)
    fill!(samples, zero(T))
    @test samplevalues(g) ≈ samplevalues(f) rtol=24eps(R)
    c[1] = 0
    @test coefficients(f)[1] == 1
    padded = @inferred resize_series(f, 7)
    @test padded(x) == f(x)
    @test resize_series(padded, 3) == f
    @test resize_series(f, 2).epslevel === nothing

    matrix = reshape(coefficients(f), :, 1)
    a = @inferred from_coefficients(F, matrix)
    @test a != f
    @test (@inferred a(x)) == reshape(f(x), :, 1)
    @test (@inferred a(x[1])) == [f(x[1])]
    @test (@inferred evaluate!(zeros(T, 1), a, x[1])) == a(x[1])
    @test (@inferred from_values(F, @inferred(samplevalues(a))))(x) ≈ a(x) rtol=24eps(R)
    @test size(@inferred a(R[])) == (0, 1)
    @test_throws DimensionMismatch evaluate!(zeros(T, length(x)), a, x)
    @test_throws ArgumentError evaluate!(zeros(Int, length(x)), f, x)
    @test_throws ArgumentError evaluate!(f.coeffs, f, R[0, 0, 0])
    @test_throws ArgumentError evaluate!(x, f, x)

    @test_throws ArgumentError from_coefficients(F, matrix; vscale=R[-1])
    @test_throws ArgumentError from_coefficients(F, c; epslevel=R(NaN))
    @test_throws DimensionMismatch from_coefficients(F, matrix; vscale=R[1, 2])
    @test_throws DimensionMismatch from_coefficients(F, zeros(T, 3, 0))
    scales = R[2]
    tol = R[eps(R)]
    raw = F(matrix, false, scales, tol)
    scales[1] = 0
    tol[1] = 1
    vscale(raw)[1] = 0
    @test vscale(raw) == R[2]
    @test raw.epslevel == R[eps(R)]
    @test !raw.ishappy
    empty = @inferred from_coefficients(F, T[])
    @test !empty.ishappy
    @test empty(x) == zeros(T, length(x))
end

for F in (Chebyshev1, Chebyshev2), T in (Float32, Float64, ComplexF32, ComplexF64)
    @testset "$F / $T" begin
        test_native_series(F, T)
    end
end

@testset "legacy conversion" begin
    for c in ([1.0, 2.0], ComplexF64[1, im], rand(4, 2), zeros(0, 1), zeros(0, 0))
        old = ChebTech2(c, false)
        f = Chebyshev2(old)
        restored = ChebTech2(f)
        @test restored.coeffs == old.coeffs
        @test !restored.ishappy
        @test size(old.coeffs, 2) == 1 ? coefficients(f) isa Vector : coefficients(f) isa Matrix
        @test restored.coeffs !== old.coeffs
        @test !Base.mightalias(restored.coeffs, f.coeffs)
    end
    for happy in (false, true)
        old = prolong(ChebTech2(), 3)
        old.ishappy = happy
        f = Chebyshev2(old)
        restored = ChebTech2(f)
        @test size(coefficients(f)) == size(samplevalues(f)) == size(restored.coeffs) == (3, 0)
        @test f.ishappy === restored.ishappy === happy
        @test f.coeffs !== old.coeffs && restored.coeffs !== f.coeffs
        @test size(f([-1.0, 1.0])) == (2, 0)
        @test size(coefficients(resize_series(f, 4))) == (4, 0)
        @test size(coefficients(resize_series(f, 0))) == (0, 0)
    end
    f = from_coefficients(Chebyshev2, ComplexF32[1, 2])
    @test ChebTech2(f).coeffs isa Matrix{Float64}
end

@testset "native coefficient transforms" begin
    for (family, kind) in ((Chebyshev1, 1), (Chebyshev2, 2)), n in (2, 3, 17, 64, 257)
        numerators = kind == 1 ? ((2n-1):-2:1) : ((n-1):-1:0)
        denominator = kind == 1 ? 2n : n-1
        reference = setprecision(BigFloat, 192) do
            wave = [cospi(BigFloat((n-1) * k) / denominator) for k in numerators]
            hcat(fill(BigFloat(2), n), im .* wave)
        end
        c = zeros(ComplexF32, n, 2)
        c[1, 1] = 2
        c[end, 2] = im
        f = from_values(family, ComplexF32.(reference))
        @test coefficients(f) ≈ c atol=8eps(Float32) rtol=0
        # Bound the error at each node so roundoff does not accumulate with
        # the number of nodes as it does in a Frobenius-norm comparison.
        @test maximum(abs, samplevalues(f) - reference) <= 8eps(Float32)
        @test all(iszero, coefficients(f)[2:2:end, 1])
        @test all(iszero, coefficients(f)[isodd(n) ? (2:2:n) : (1:2:n), 2])
    end

    n = 8192
    serial = ExecutionOptions(threading=:serial)
    planner_threads() = ChebfunCore._fft_has_thread_query() ? FFTW.get_num_threads() : nothing
    before = (planner_threads(), BLAS.get_num_threads())
    x = [Float32(sin(i/13+j)) for i in 1:n, j in 1:16]
    for family in (Chebyshev1, Chebyshev2)
        a = from_values(family, x; execution=serial)
        b = from_values(family, x)
        @test a == b
        @test samplevalues(b) == samplevalues(a; execution=serial)
        @test maximum(abs, samplevalues(b) - x) < 16eps(Float32)
    end
    @test (planner_threads(), BLAS.get_num_threads()) == before
end

@testset "Single-precision transforms against double precision" begin
    serial = ExecutionOptions(threading=:serial)
    for n in (1:9..., 16, 17, 255, 256, 1024, 65537, 262145)
        samples = Float32[sin(i/13) for i in 1:n]
        for u in (samples, hcat(complex.(samples), complex.(samples, reverse(samples))))
            wide = widen.(u)
            for family in (Chebyshev1, Chebyshev2, FourierSeries)
                f = from_values(family, u; execution=serial)
                ref = from_values(family, wide; execution=serial)
                @test real(eltype(coefficients(f))) === Float32
                @test maximum(abs, coefficients(f) - coefficients(ref)) <= 8eps(Float32)
                # Compare inverse transforms on identical coefficients so
                # the reference isolates error in this direction.
                values = samplevalues(from_coefficients(family, u); execution=serial)
                expected = samplevalues(from_coefficients(family, wide); execution=serial)
                @test maximum(abs, values - expected) <= 8eps(Float32) * max(1, maximum(abs, expected))
            end
            for (forward, inverse) in ((chebfun_dct, chebfun_idct), (chebfun_dst, chebfun_idst)), kind in 1:4
                for transform in (forward, inverse)
                    actual = transform(u, kind)
                    expected = transform(wide, kind)
                    if n == 1 && transform === chebfun_idct && kind == 1
                        @test isequal(actual, expected)
                    else
                        @test maximum(abs, actual - expected) <= 8eps(Float32) * max(1, maximum(abs, expected))
                    end
                end
            end
        end
    end
end

@testset "Native Chebyshev coefficients from large single-precision samples" begin
    serial = ExecutionOptions(threading=:serial)
    for family in (Chebyshev1, Chebyshev2), T in (Float32, ComplexF32)
        u = fill(T(2f37), 17)
        u[1] = T(2.1f37)
        T === ComplexF32 && (u[3] += ComplexF32(0, 1f36))
        actual = coefficients(from_values(family, u; execution=serial))
        expected = coefficients(from_values(family, widen.(u); execution=serial))
        @test eltype(actual) === T
        @test all(isfinite, actual)
        @test maximum(abs, actual - expected) <= 8eps(Float32) * maximum(abs, expected)
    end
end

@testset "Native Chebyshev samples from large single-precision coefficients" begin
    serial = ExecutionOptions(threading=:serial)
    cases = ((Chebyshev1, Float32[-6.5f37, -2.9f38, 2.3f38]),
             (Chebyshev2, ComplexF32[
                 -7.802844f36 - 4.094448f37im, 2.020041f38 - 1.0650904f38im,
                 -2.6219913f37 + 3.68651f36im, -1.823119f38 - 9.542073f37im,
                 -1.987332f37 - 6.7066384f37im]))
    for (family, c) in cases
        actual = samplevalues(from_coefficients(family, c); execution=serial)
        expected = samplevalues(from_coefficients(family, widen.(c)); execution=serial)
        @test eltype(actual) === eltype(c)
        @test all(isfinite, actual)
        @test maximum(abs, actual - expected) <= 8eps(Float32) * maximum(abs, expected)
    end
end
