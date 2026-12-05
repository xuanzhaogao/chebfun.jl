using ChebfunCore, Test

struct _FourierFitSine{T}
    scale::T
end
(op::_FourierFitSine)(x) = op.scale * sinpi(x)
_fourier_fit_pair(x) = (sinpi(x), im * cospi(2x))
_fourier_fit_typed(op, options, ::Type{T}) where {T} =
    approximate(FourierSeries, op; options, value_type=T)

@testset "Fourier callable construction" begin
    for R in (Float32, Float64), refinement in (:nested, :resampling)
        x = R[-0.75, 0.125, 0.875]
        options = ApproximationOptions(FourierSeries, R; refinement)
        for T in (R, Complex{R})
            op = _FourierFitSine(T <: Real ? T(2) : T(1 + im))
            f = @inferred approximate(FourierSeries, op; options)
            @test eltype(f) === T
            @test coefficients(f) isa Vector{Complex{R}}
            @test ishappy(f) && length(f) == 3
            @test f(x) ≈ op.(x) atol=8eps(R)
            @test vscale(f) ≈ abs(op.scale)
            @test f.epslevel isa R
            @test approximate(FourierSeries, op; options,
                execution=ExecutionOptions(threading=:serial)) == f
            component = @inferred _fourier_fit_typed(VecOp(y -> reshape(op.(y), :, 1)), options, T)
            @test coefficients(component) isa Matrix{Complex{R}}
            @test ncomponents(component) == 1 && size(component(x)) == (3, 1)
            @test component(x) ≈ reshape(op.(x), :, 1) atol=8eps(R)
            @test component.epslevel isa Vector{R}
        end
        f = @inferred approximate(FourierSeries, _fourier_fit_pair; options)
        @test eltype(f) === Complex{R}
        @test f(x) ≈ hcat(sinpi.(x), im .* cospi.(2x)) atol=8eps(R)
        @test all(isreal, f(x)[:, 1])
    end
end

@testset "Fourier fit grids and endpoint samples" begin
    for R in (Float32, Float64)
        batches = Vector{R}[]
        op = VecOp(x -> begin
            push!(batches, copy(x))
            x
        end)
        options = ApproximationOptions(FourierSeries, R; fixed_length=7)
        f = @inferred approximate(FourierSeries, op; options)
        @test length(f) == 7 && ishappy(f) && f.epslevel === nothing
        grid = only(batches)
        @test grid[1] == -one(R) && grid[end] == one(R)
        @test grid[1:end-1] ≈ R.(trigpts(TrigTech, 7)) atol=eps(R)
        R === Float64 && @test grid == [trigpts(TrigTech, 7); 1.0]
        averages = copy(only(batches)[1:end-1])
        averages[1] = 0
        @test samplevalues(f) ≈ averages atol=4eps(R)
        empty!(batches)
        f = @inferred approximate(FourierSeries, op;
            options=ApproximationOptions(FourierSeries, R; fixed_length=0))
        @test length(f) == 0 && ishappy(f) && f.epslevel === nothing
        @test batches == [R[]]
        pointwise = @inferred approximate(FourierSeries, _fourier_fit_pair;
            options=ApproximationOptions(FourierSeries, R; fixed_length=0))
        @test size(coefficients(pointwise)) == (0, 0)
    end

    for (refinement, lengths) in ((:nested, (32, 64, 128)),
                                  (:resampling, (32, 64, 96, 128)))
        batches = Vector{Float64}[]
        op = VecOp(x -> begin
            push!(batches, copy(x))
            x
        end)
        options = ApproximationOptions(FourierSeries; refinement, max_length=128, sample_test=false)
        f = approximate(FourierSeries, op; options)
        @test !ishappy(f) && length(f) == 128
        @test batches[1] == [trigpts(16); 1.0]
        for (batch, n) in zip(batches[2:end], lengths)
            expected = refinement === :nested ? trigpts(n)[2:2:end] : [trigpts(n); 1.0]
            @test batch == expected
        end
        @test length(batches) == length(lengths) + 1
    end

    options = ApproximationOptions(FourierSeries; max_length=8, sample_test=false)
    f = approximate(FourierSeries, identity; options)
    @test !ishappy(f) && length(f) == 8

    initial = Vector{Float64}[]
    op = VecOp(x -> (push!(initial, copy(x)); x))
    options = ApproximationOptions(FourierSeries; min_samples=33, max_length=32, sample_test=false)
    approximate(FourierSeries, op; options)
    @test only(initial) == [trigpts(32); 1.0]
end

@testset "Fourier resampling cutoff on MATLAB's adaptive grid" begin
    highcos(x) = cos(53 * pi * x)
    options = ApproximationOptions(FourierSeries; refinement=:resampling)
    f = @inferred approximate(FourierSeries, highcos; options)
    @test ishappy(f) && length(f) == 111 # R2025a, standard convergence
    x = [-0.77, -0.13, 0.25, 0.5, 0.63]
    @test maximum(abs, f(x) - highcos.(x)) <= 96eps()
end

@testset "Fourier fit convergence and sample tests" begin
    aliased(x) = cospi(16x)
    fit = approximate(FourierSeries, aliased;
        options=ApproximationOptions(FourierSeries; sample_test=false))
    @test length(fit) == 1 && ishappy(fit)
    fit = approximate(FourierSeries, aliased)
    @test length(fit) == 33 && ishappy(fit)
    @test fit(0.37) ≈ aliased(0.37) atol=16eps()

    for R in (Float32, Float64), convergence in (:standard, :classic, :plateau)
        options = ApproximationOptions(FourierSeries, R; convergence, rtol=R[2eps(R), 4eps(R)])
        context = ConstructionContext(R; hscale=2, vscale=R[2, 3])
        op(x) = (sinpi(x), cospi(x))
        f = approximate(FourierSeries, op; options, context)
        @test ishappy(f) && length(f) == 3
        @test f(R(0.25)) ≈ collect(op(R(0.25))) atol=8eps(R)
        @test f.epslevel isa Vector{R}
        @test all(f.epslevel .>= R[2eps(R), 4eps(R)])
        @test vscale(f) ≈ ones(R, 2)
    end
    for convergence in (:strict, :loose)
        options = ApproximationOptions(FourierSeries; convergence)
        @test_throws ChebfunError approximate(FourierSeries, cospi; options)
    end

    for refinement in (:nested, :resampling)
        options = ApproximationOptions(FourierSeries; refinement, max_length=32, sample_test=false)
        width_change = VecOp(x -> length(x) == 17 ? [x x] : reshape(x, :, 1))
        shape_change = VecOp(x -> length(x) == 17 ? x : reshape(x, :, 1))
        type_change = VecOp(x -> length(x) == 17 ? x : complex.(x, 1.0))
        @test_throws DimensionMismatch approximate(FourierSeries, width_change; options)
        @test_throws DimensionMismatch approximate(FourierSeries, shape_change; options)
        @test_throws InexactError approximate(FourierSeries, type_change; options)
        @test coefficients(approximate(FourierSeries, type_change; options, value_type=ComplexF64)) isa Vector{ComplexF64}
    end
    changing_reality = VecOp(x -> length(x) == 17 ? complex.(hcat(x, x)) :
        hcat(cospi.(x), im .* sinpi.(x)))
    options = ApproximationOptions(FourierSeries; refinement=:resampling, max_length=32,
                                  sample_test=false)
    f = approximate(FourierSeries, changing_reality; options)
    @test ishappy(f) && f.kind == [true, false]
    @test f(0.25) ≈ [cospi(0.25), im * sinpi(0.25)] atol=8eps()

end

@testset "legacy TrigTech construction callbacks" begin
    calls = Vector{Float64}[]
    op = VecOp(x -> begin
        push!(calls, copy(x))
        [sinpi.(x) im .* cospi.(2x)]
    end)
    f = trigtech(op)
    @test calls == [[2 * 0.376989633393435 - 1], [trigpts(16); 1.0],
                   [-0.357998918959666, 0.036785641195074]]
    @test f.isReal == [true, false]
    @test ishappy(f)
    expected_calls = copy(calls)
    empty!(calls)
    checks = Int[]
    checker = (f, values, data, pref) -> begin
        @test values === f.values
        @test pref.custom_state == :available
        @test size(data.vscale) == (1, 2)
        push!(checks, length(f))
        return ChebfunCore.standardCheck(f, values, data, pref)
    end
    custom_pref = ChebfunCore.techPref(TrigTech)
    custom_pref.happinessCheck = checker
    custom_pref.custom_state = :available
    custom = ChebfunCore.populate(TrigTech(), op, nothing, custom_pref)
    @test calls == expected_calls && checks == [16]
    @test custom.coeffs == f.coeffs && custom.values == f.values
    @test custom.isReal == f.isReal && ishappy(custom) == ishappy(f)

    empty!(calls)
    f = trigtech(op, nothing, MStruct(fixedLength=7))
    @test calls == [[trigpts(TrigTech, 7); 1.0]]
    @test length(f) == 7 && ishappy(f)
    seen = Vector{Float64}[]
    nested = VecOp(x -> (push!(seen, copy(x)); sinpi.(x)))
    previous = sinpi.(trigpts(16))
    direct, gave_up = ChebfunCore.refine(TrigTech, nested, previous,
        MStruct(refinementFunction="nested", maxLength=32))
    @test !gave_up && size(direct) == (32, 1)
    @test seen == [trigpts(32)[2:2:end]]
    @test direct[1:2:end, 1] == previous

    singleton_probe = VecOp(x -> length(x) == 2 ? [1.0] : ones(length(x)))
    @test length(trigtech(singleton_probe)) == 1
    oversized_probe = VecOp(x -> length(x) == 2 ? ones(3) : ones(length(x)))
    @test_throws DimensionMismatch trigtech(oversized_probe)
end

@testset "Fourier custom refinement and convergence" begin
    batches = Int[]
    refinement = (op, previous, options) -> begin
        n = previous === nothing ? 8 : 2length(previous)
        push!(batches, n)
        return op.(trigpts(TrigTech, n)), false
    end
    convergence = (c, samples, context, options) -> begin
        @test length(c) == length(samples)
        @test context.vscale == 2
        return length(c) >= 16, 3, 3eps()
    end
    options = ApproximationOptions(FourierSeries; refinement, convergence, sample_test=false)
    f = approximate(FourierSeries, sinpi; options, context=ConstructionContext(; vscale=2))
    @test batches == [8, 16]
    @test length(f) == 3 && ishappy(f) && f.epslevel == 3eps()
    @test f(0.37) ≈ sinpi(0.37) atol=4eps()
end

@testset "Fourier sample ownership and nonfinite samples" begin
    for fixed_length in (nothing, 9)
        buffer = zeros(2)
        op = x -> begin
            buffer[1] = sinpi(x)
            buffer[2] = cospi(2x)
            return buffer
        end
        options = ApproximationOptions(FourierSeries; fixed_length)
        f = @inferred approximate(FourierSeries, op; options)
        @test f(0.375) ≈ [sinpi(0.375), cospi(0.75)] atol=8eps()
    end
    at_zero(x) = x == 0 ? NaN : cospi(x)
    @test_throws ChebfunError("CHEBFUN:TRIGTECH:populate:isNan",
        "Cannot handle functions that evaluate to Inf or NaN.") approximate(FourierSeries, at_zero)
    @test_throws ChebfunError("CHEBFUN:TRIGTECH:standardCheck:nanEval",
        "Function returned NaN when evaluated.") trigtech(at_zero)
end

@testset "Fourier classic convergence with one tail score per column" begin
    options = ApproximationOptions(FourierSeries; convergence=:classic, max_length=6,
                                  rtol=[1e-7, 1e-4], sample_test=false)
    f = approximate(FourierSeries, _ -> (1.0, 2.0); options)
    @test ishappy(f) && length(f) == 1
    @test f(0.375) == [1.0, 2.0]
end
