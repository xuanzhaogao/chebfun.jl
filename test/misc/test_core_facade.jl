using Chebfun, LinearAlgebra, Test

@testset "native Core facade" begin
    for name in (
        :Chebyshev1, :Chebyshev2, :FourierSeries, :ApproximationOptions, :ConstructionContext,
        :ExecutionOptions, :set_threading!, :ClenshawWorkspace, :FourierWorkspace, :approximate,
        :from_values, :from_coefficients, :coefficients, :samplevalues, :ncoefficients,
        :ncomponents, :evaluate!, :barycentric!, :chop_index, :resize_series, :ChebyshevGrid,
        :LegendreGrid, :JacobiGrid, :QuadratureOptions, :nodes, :quadrature,
        :barycentric_weights, :angles, :differentiation_matrix,
    )
        @test name in names(Chebfun)
        @test getfield(Chebfun, name) === getfield(Chebfun.ChebfunCore, name)
    end
    @test Chebfun.diff === Base.diff
    @test Chebfun.sum === Base.sum
    @test Chebfun.norm === LinearAlgebra.norm

    f = @inferred approximate(Chebyshev2, cos; options=ApproximationOptions())
    x = @inferred nodes(ChebyshevGrid{2}(), 17)
    y = similar(x)
    @test (@inferred evaluate!(y, f, x)) === y
    @test y ≈ cos.(x) atol=8eps() rtol=0
    g = @inferred approximate(FourierSeries, cospi; options=ApproximationOptions(FourierSeries))
    @test (@inferred g(0.25)) ≈ cospi(0.25) atol=8eps() rtol=0
end

@testset "legacy Core facade" begin
    original = chebfunpref()
    try
        Chebfun.chebfunpref_setDefaults("factory")
        @test chebfunpref().tech === ChebTech2
        @test chebfunpref().chebfuneps == eps()
        Chebfun.chebfunpref_setDefaults(:fixedLength, 9)
        @test length(chebfun(cos)) == 9
        @test length(Chebfun.chebtech2(cos, nothing, MStruct(fixedLength=5))) == 5
        p = chebfunpref()
        p.fixedLength = 3
        @test chebfunpref().fixedLength == 9
    finally
        Chebfun.chebfunpref_setDefaults(original)
    end

    refinements = Ref(0)
    checks = Ref(0)
    refine_callback = (op, values, pref) -> begin
        refinements[] += 1
        @test isempty(values)
        @test pref.minSamples == 17
        Chebfun.evalop(op, [-1.0, 0.0, 1.0]), false
    end
    check_callback = (f, values, data, pref) -> begin
        checks[] += 1
        @test f isa ChebTech2
        @test size(values) == (3, 1)
        @test data.hscale == 2.0
        @test pref.sampleTest
        true, 2
    end
    p = MStruct(refinementFunction=refine_callback, happinessCheck=check_callback)
    f = Chebfun.chebtech2(identity, MStruct(hscale=2.0), p)
    @test refinements[] == checks[] == 1
    @test ishappy(f) && length(f) == 2 && Chebfun.feval(f, 0.25) == 0.25

    warnid = "CHEBFUN:TRIGTECH:techPref:unknownPref"
    previous_warning = lastwarn()
    previous_state = Chebfun.warning_state(warnid)
    try
        warning_on(warnid)
        @test_logs (:warn, r"CHEBFUN:TRIGTECH:techPref:unknownPref") Chebfun.techPref(TrigTech, MStruct(useTurbo=true))
        @test lastwarn()[2] == warnid
    finally
        Chebfun.warning_set(warnid, previous_state)
        lastwarn(previous_warning...)
    end
    err = try
        Chebfun.trigtech(cospi, nothing, MStruct(happinessCheck="strict"))
        nothing
    catch e
        e
    end
    @test err isa ChebfunError && err.identifier == "CHEBFUN:TRIGTECH:happinessCheck:strictCheck"

    p = copy(f)
    p.coeffs = [2, 3]
    p.ishappy = false
    @test Chebfun.feval(p, 0.25) == 2.75 && !ishappy(p)
    @test Chebfun.feval(f, 0.25) == 0.25 && ishappy(f)

    t = trigtech(cospi)
    t.coeffs = reshape(ComplexF64[0, 2, 0], :, 1)
    t.values = fill(3.0, 3, 1)
    t.isReal = [false]
    @test Chebfun.feval(t, 0.25) == 2.0
    @test t.values == fill(3.0, 3, 1) && !isreal(t)
end
