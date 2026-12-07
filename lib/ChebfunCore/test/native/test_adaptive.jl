struct _AdaptiveSine{T}
    scale::T
end
(op::_AdaptiveSine)(x) = op.scale * sin(x)
_adaptive_array(x) = (sin(x), cos(x))
_adaptive_typed(F, op, opts, ::Type{T}) where {T} = approximate(F, op; options=opts, value_type=T)

struct _AdaptiveErasedCallback
    f::Function
end
(op::_AdaptiveErasedCallback)(x) = op.f(x)

@testset "first-kind FFT fallback inference" begin
    for T in (Float32, Float64, ComplexF32, ComplexF64)
        data = reshape(T.(1:17), :, 1)
        coeffs = @inferred ChebfunCore._chebtech1_values_fft(data, false)
        @test coeffs isa Matrix{T}
        @test @inferred(ChebfunCore._chebtech1_coeffs_fft(coeffs, false)) isa Matrix{T}
    end
end

@testset "adaptive construction" begin
    for F in (Chebyshev1, Chebyshev2), T in (Float32, Float64, ComplexF32, ComplexF64)
        R = real(T)
        x = R[-0.75, 0.125, 0.875]
        op = _AdaptiveSine(T <: Complex ? T(1 + im) : T(2))
        opts = ApproximationOptions(R)
        series = @inferred _adaptive_typed(F, op, opts, T)
        @test @inferred(approximate(F, op; options=opts)) == series
        @test eltype(series) === T
        @test series.coeffs isa Vector{T}
        @test ishappy(series)
        @test series.epslevel isa R
        @test series(x) ≈ op.(x) atol=8eps(R)
        @test vscale(series) isa R
        @test approximate(F, op; options=opts, execution=ExecutionOptions(threading=:serial)) == series

        component = @inferred _adaptive_typed(F, VecOp(y -> reshape(T.(op.(y)), :, 1)), opts, T)
        @test component.coeffs isa Matrix{T}
        @test component(x) ≈ reshape(op.(x), :, 1) atol=8eps(R)
        @test vscale(component) isa Vector{R}
        @test component.epslevel isa Vector{R}
        array = @inferred _adaptive_typed(F, _adaptive_array, opts, T)
        @test size(array(x)) == (3, 2)
        @test array(x) ≈ hcat(sin.(x), cos.(x)) atol=8eps(R)
    end

    fixed = @inferred _adaptive_typed(Chebyshev2, _AdaptiveSine(1f0),
        ApproximationOptions(Float32; fixed_length=9), Float32)
    @test length(fixed) == 9 && ishappy(fixed) && fixed.epslevel === nothing
    exhausted = approximate(Chebyshev2, x -> cos(50x);
        options=ApproximationOptions(; min_samples=33, max_length=21))
    @test length(exhausted) == 21 && !ishappy(exhausted)

    context = ConstructionContext(Float32; hscale=2, vscale=[2, 1])
    fit = approximate(Chebyshev1, _adaptive_array; options=ApproximationOptions(Float32), context)
    @test eltype(fit) === Float32
    outer = sin(Float32(pi) * (16f0 / 34))
    @test vscale(fit) ≈ Float32[sin(outer), 1] rtol=eps(Float32)
    @test fit.epslevel ≈ Float32[2 / sin(outer), 2] .* eps(Float32) rtol=eps(Float32)
    @test_throws DimensionMismatch approximate(Chebyshev2, sin; context)

    for refinement in (:nested, :resampling)
        opt = ApproximationOptions(; refinement, max_length=33)
        width_change = VecOp(x -> length(x) == 17 ? hcat(sin.(x), cos.(x)) : reshape(x, :, 1))
        type_change = VecOp(x -> length(x) == 17 ? cos.(50x) : complex.(x, x))
        @test_throws DimensionMismatch approximate(Chebyshev2, width_change; options=opt)
        @test_throws InexactError approximate(Chebyshev2, type_change; options=opt)
        @test approximate(Chebyshev2, type_change; options=opt, value_type=ComplexF64).coeffs isa Vector{ComplexF64}
    end

    shape_change = VecOp(x -> length(x) == 17 ? cos.(50x) : reshape(x, :, 1))
    @test_throws DimensionMismatch approximate(Chebyshev2, shape_change)
    bad_rows = VecOp(x -> zeros(length(x) - 1, 2))
    @test_throws DimensionMismatch approximate(Chebyshev2, bad_rows)
    @test_throws ChebfunError approximate(Chebyshev2, exp; options=ApproximationOptions(; convergence=:loose))

    # Compatibility has always accepted promotion after the first batch.
    changing = VecOp(x -> length(x) == 17 ? cos.(50x) : complex.(x, x))
    legacy = chebtech2(changing, nothing, MStruct(maxLength=33, sampleTest=false))
    legacy_custom = chebtech2(changing, nothing,
        MStruct(maxLength=33, sampleTest=false, happinessCheck=ChebfunCore.standardCheck))
    @test legacy.coeffs isa Matrix{ComplexF64}
    @test legacy.coeffs == legacy_custom.coeffs && ishappy(legacy) == ishappy(legacy_custom)

    endpoint(x) = @assert(-1 < x < 1) # Endpoint evaluations must be skipped.
    noendpoints(x) = (endpoint(x); x^2 + 2)
    fit = approximate(Chebyshev2, noendpoints; options=ApproximationOptions(; extrapolate=true))
    @test ishappy(fit) && length(fit) == 3
    @test fit.([-1., 1.]) ≈ [3., 3.]

    for refinement in (:nested, :resampling)
        tiny = approximate(Chebyshev2, identity; options=ApproximationOptions(; min_samples=1, refinement))
        @test ishappy(tiny) && length(tiny) == 2
    end

    aliased(x) = cos(32acos(x))
    @test length(approximate(Chebyshev2, aliased; options=ApproximationOptions(; sample_test=false))) == 1
    @test length(approximate(Chebyshev2, aliased)) == 33

    turbo = approximate(Chebyshev2, exp; options=ApproximationOptions(Float32; turbo=true, fixed_length=8))
    @test ishappy(turbo) && length(turbo) == 8 && eltype(turbo) === Float32
    @test turbo(0.375f0) ≈ exp(0.375f0) atol=8eps(Float32)

    zero_fit = approximate(Chebyshev2, _ -> 0.0; context=ConstructionContext(vscale=1))
    @test ishappy(zero_fit) && vscale(zero_fit) == 0.0
    @test zero_fit.epslevel === nothing
end

@testset "legacy adaptive dimension errors" begin
    pref = MStruct(maxLength=33, sampleTest=false)
    wrong_rows = VecOp(x -> length(x) == 17 ? cos.(50 .* x) : [0.0])
    wrong_width = VecOp(x -> length(x) == 17 ? cos.(50 .* x) : hcat(x, x))
    @test_throws DimensionMismatch chebtech2(wrong_rows, nothing, pref)
    @test_throws DimensionMismatch chebtech2(wrong_width, nothing, pref)
    strict = MStruct(happinessCheck="strict", chebfuneps=[eps() eps() eps()], sampleTest=false)
    @test_throws DimensionMismatch chebtech2(x -> [x, x^2], nothing, strict)
end

@testset "legacy sample test uses the original tolerance row" begin
    op(x) = 1 + 0.004cos(32acos(x))
    pref = MStruct(chebfuneps=[eps() 1e-4], maxLength=65)
    f = chebtech2(op, nothing, pref)
    @test ishappy(f) && length(f) == 33  # MATLAB R2025a
    @test feval(f, 0.375) ≈ 1.003859663197372 atol=8eps() rtol=0

    pref.happinessCheck = ChebfunCore.standardCheck
    legacy = chebtech2(op, nothing, pref)
    @test ishappy(legacy) && legacy.coeffs == f.coeffs
end

@testset "legacy sample test row broadcasting" begin
    @testset "$ctor" for ctor in (chebtech1, chebtech2)
        batches = Int[]
        oversize = VecOp(x -> begin
            push!(batches, length(x))
            length(x) == 2 ? ones(3) : ones(length(x))
        end)
        @test_throws DimensionMismatch ctor(oversize)
        @test batches == [17, 2]

        empty!(batches)
        constant = VecOp(x -> begin
            push!(batches, length(x))
            length(x) == 2 ? [1.0] : ones(length(x))
        end)
        fit = ctor(constant)
        @test ishappy(fit) && length(fit) == 1 && feval(fit, 0.375) == 1
        @test batches == [17, 2]

        first_only = VecOp(x -> length(x) == 2 ? [first(x)] : x)
        fit = ctor(first_only, nothing, MStruct(maxLength=17))
        @test !ishappy(fit)
    end
end

@testset "zero fixed length" begin
    for F in (Chebyshev1, Chebyshev2), turbo in (false, true)
        options = ApproximationOptions(Float32; fixed_length=0, turbo, max_length=17)
        scalar = @inferred approximate(F, sin; options)
        tuple = @inferred approximate(F, _adaptive_array; options)
        array = @inferred approximate(F, x -> [x, x^2]; options)
        batch = @inferred approximate(F, VecOp(x -> hcat(x, x)); options)
        complex_tuple = @inferred approximate(F, x -> (x, im*x); options)
        for fit in (scalar, tuple, array, batch, complex_tuple)
            @test length(fit) == 0 && ishappy(fit) && fit.epslevel === nothing
        end
        @test coefficients(scalar) isa Vector{Float32}
        @test size(coefficients(tuple)) == size(coefficients(array)) == (0, 0)
        @test size(coefficients(batch)) == (0, 2)
        @test coefficients(complex_tuple) isa Matrix{ComplexF32}

        context = ConstructionContext(Float32; vscale=[1, 2])
        empty_batch = VecOp(x -> similar(x, 0, 0))
        for op in (_adaptive_array, empty_batch)
            fit = @inferred approximate(F, op; options, context)
            @test ishappy(fit) && fit.epslevel === nothing
            @test size(coefficients(fit)) == (0, 0)
            @test isempty(vscale(fit))
        end

        two_components = VecOp(x -> hcat(x, x.^2))
        fit = @inferred approximate(F, two_components; options, context)
        @test length(fit) == 0 && ishappy(fit) && fit.epslevel === nothing
        @test size(coefficients(fit)) == (0, 2)
        @test vscale(fit) == zeros(Float32, 2)

        one_scale = ConstructionContext(Float32; vscale=[1])
        @test_throws DimensionMismatch approximate(F, two_components; options, context=one_scale)
        @test_throws DimensionMismatch approximate(F, sin; options, context)
    end
end

@testset "zero fixed length with unknown callback width" begin
    op = _AdaptiveErasedCallback(x -> (x, x^2))
    unsampled = _ -> error("a zero-length fit should not evaluate pointwise callbacks")
    context = ConstructionContext(vscale=[1.0, 2.0])
    for F in (Chebyshev1, Chebyshev2), turbo in (false, true)
        @testset "$F, turbo=$turbo" begin
            options = ApproximationOptions(; fixed_length=0, turbo)
            fit = approximate(F, op; options, context)
            @test ishappy(fit) && fit.epslevel === nothing
            @test coefficients(fit) == zeros(0, 0)
            @test isempty(vscale(fit))
            empty_fit = approximate(F, unsampled; options, context)
            @test ishappy(empty_fit) && coefficients(empty_fit) == zeros(0, 0)
        end
    end
end

@testset "legacy resampling with changing component width" begin
    for ctor in (chebtech1, chebtech2)
        batches = Int[]
        op = VecOp(x -> begin
            push!(batches, length(x))
            length(x) == 17 ? cos.(50 .* x) : hcat(x, x.^2)
        end)
        pref = MStruct(refinementFunction="resampling", maxLength=33, sampleTest=false)
        f = ctor(op, nothing, pref)
        # The full grid that changed width is sampled again on restart.
        @test batches == [17, 33, 33]
        @test ishappy(f) && length(f) == 3
        @test feval(f, [0.375]) ≈ [0.375 0.140625] atol=8eps()
    end
end

@testset "pointwise callbacks can reuse an array buffer" begin
    for F in (Chebyshev1, Chebyshev2), fixed_length in (9, nothing)
        buffer = zeros(2)
        function buffered(x)
            buffer[1] = x
            buffer[2] = x^2
            return buffer
        end
        options = ApproximationOptions(; fixed_length)
        f = @inferred approximate(F, buffered; options)
        @test f(0.3) ≈ [0.3, 0.09] atol=8eps()
    end
end

@testset "native strict convergence retains signed coefficients" begin
    options = ApproximationOptions(convergence=:strict, sample_test=false)
    for F in (Chebyshev1, Chebyshev2)
        f = approximate(F, x -> 1 - x/2; options)
        g = approximate(F, x -> (1 - x/2, 1 + im*x/2); options)
        @test f.ishappy && length(f) == 2
        @test f(1.0) ≈ 0.5 atol=8eps()
        @test g.ishappy && length(g) == 2
        @test g(1.0) ≈ [0.5, 1 + im/2] atol=8eps()
    end
end

@testset "mixed tuple callback inference" begin
    for F in (Chebyshev1, Chebyshev2), R in (Float32, Float64)
        options = ApproximationOptions(R)
        f = @inferred approximate(F, x -> (x, im*x); options)
        @test eltype(f) === Complex{R}
        @test f(R(0.25)) ≈ Complex{R}[0.25, 0.25im] atol=8eps(R)
    end
end

@testset "vector-backed adaptive fits infer both transform directions" begin
    opts = ApproximationOptions(; refinement=:resampling)
    oscillating(::Type{T}) where {T} = x -> T(sin(50x))
    for F in (Chebyshev1, Chebyshev2), T in (Float64, ComplexF64)
        fit = @inferred _adaptive_typed(F, oscillating(T), opts, T)
        @test coefficients(fit) isa Vector{T}
        @test (@inferred samplevalues(fit)) isa Vector{T}
        @test fit.ishappy
        @test fit(0.25) ≈ sin(12.5) atol=64eps()
    end
end

@testset "adaptive construction against MATLAB R2025a" begin
    # Output at x=.375 from chebtech1/2 with the listed preferences.
    # Three first-kind tails at roundoff require the comparison FFT backend.
    matlab_fft = ChebfunCore.FFTW.version == v"3.3.8"
    cases = (
        (ChebfunCore.mexp, ApproximationOptions(), ConstructionContext(),
         (15, true, [reinterpret(Float64, 0x3ff747a513dbef6b)]),
         (15, true, [reinterpret(Float64, 0x3ff747a513dbef6a)]),
        ),
        (x -> cos(49x), ApproximationOptions(; refinement=:resampling), ConstructionContext(),
         (89, true, [reinterpret(Float64, 0x3fec76bfbec19fc0)]),
         (89, true, [reinterpret(Float64, 0x3fec76bfbec19fc4)]),
        ),
        (x -> 1 / (1 + 16x^2), ApproximationOptions(), ConstructionContext(),
         (matlab_fft ? 147 : nothing, true, [reinterpret(Float64, 0x3fd3b13b13b13b14)]),
         (151, true, [reinterpret(Float64, 0x3fd3b13b13b13b14)]),
        ),
        (x -> sqrt(1.02 - x), ApproximationOptions(), ConstructionContext(),
         (matlab_fft ? 146 : nothing, true, [reinterpret(Float64, 0x3fe9b32673234978)]),
         (143, true, [reinterpret(Float64, 0x3fe9b32673234979)]),
        ),
        (x -> ChebfunCore.mexp((1 + 2im) * x), ApproximationOptions(), ConstructionContext(),
         (matlab_fft ? 19 : nothing, true, [complex(reinterpret(Float64, 0x3ff1089b14e6c730), reinterpret(Float64, 0x3fefbca65b42cace))]),
         (19, true, [complex(reinterpret(Float64, 0x3ff1089b14e6c730), reinterpret(Float64, 0x3fefbca65b42cacd))]),
        ),
        (x -> (ChebfunCore.mexp(x), sin(2x), x^4), ApproximationOptions(; rtol=[eps(), 2eps(), eps()]), ConstructionContext(; vscale=[2.0, 1.0, 1.0]),
         (18, true, [reinterpret(Float64, 0x3ff747a513dbef6b), reinterpret(Float64, 0x3fe5cffc16bf8f0e), reinterpret(Float64, 0x3f94400000000010)]),
         (18, true, [reinterpret(Float64, 0x3ff747a513dbef6a), reinterpret(Float64, 0x3fe5cffc16bf8f0e), reinterpret(Float64, 0x3f94400000000000)]),
        ),
        (ChebfunCore.mexp, ApproximationOptions(; fixed_length=9), ConstructionContext(),
         (9, true, [reinterpret(Float64, 0x3ff747a514d11e8d)]),
         (9, true, [reinterpret(Float64, 0x3ff747a5137b3798)]),
        ),
        (ChebfunCore.mexp, ApproximationOptions(; convergence=:classic), ConstructionContext(),
         (15, true, [reinterpret(Float64, 0x3ff747a513dbef6b)]),
         (15, true, [reinterpret(Float64, 0x3ff747a513dbef6a)]),
        ),
        (ChebfunCore.mexp, ApproximationOptions(; convergence=:strict, rtol=8eps()), ConstructionContext(),
         (14, true, [reinterpret(Float64, 0x3ff747a513dbef6f)]),
         (14, true, [reinterpret(Float64, 0x3ff747a513dbef6e)]),
        ),
        (ChebfunCore.mexp, ApproximationOptions(; convergence=:plateau, rtol=1e-12), ConstructionContext(),
         (17, true, [reinterpret(Float64, 0x3ff747a513dbef6b)]),
         (17, true, [reinterpret(Float64, 0x3ff747a513dbef6a)]),
        ),
        (x -> x^2 + 2, ApproximationOptions(; extrapolate=true), ConstructionContext(),
         (3, true, [reinterpret(Float64, 0x40011fffffffffff)]),
         (3, true, [reinterpret(Float64, 0x4001200000000000)]),
        ),
        (x -> cos(49x), ApproximationOptions(; min_samples=33, max_length=21), ConstructionContext(),
         (21, false, [reinterpret(Float64, 0xbfe4c83388bc1440)]),
         (21, false, [reinterpret(Float64, 0xbfedfa7d871607c1)]),
        ),
    )
    for (op, options, context, first_kind, second_kind) in cases
        for (F, fixture) in ((Chebyshev1, first_kind), (Chebyshev2, second_kind))
            n, happy, value = fixture
            f = approximate(F, op; options, context)
            n === nothing || @test length(f) == n
            @test ishappy(f) == happy
            @test [f(0.375);] ≈ value atol=8eps()
        end
    end
end
