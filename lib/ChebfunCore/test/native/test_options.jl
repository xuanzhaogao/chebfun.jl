@testset "approximation options" begin
    o = @inferred ApproximationOptions(Float32)
    @test o.rtol === eps(Float32)
    @test o.min_samples == 17 && o.max_length == 65537
    @test o.fixed_length === nothing
    @test !o.extrapolate && o.sample_test && !o.turbo
    @test ApproximationOptions(TrigTech).max_length == 65536
    callback = (op, values, pref) -> (values, true)
    p = chebfunpref(MStruct(tech=TrigTech, chebfuneps=[1e-8, 1e-9],
                             maxLength=300, sampleTest=false))
    q = MStruct(maxLength=500, fixedLength=4, refinementFunction=callback,
                happinessCheck=:CLASSIC, extrapolate=1)
    o = ApproximationOptions(Chebyshev2, p, q)
    @test o.rtol == [1e-8, 1e-9]
    p.chebfuneps[1] = 1
    @test o.rtol[1] == 1e-8
    @test o.fixed_length === 4 && o.max_length == 500
    @test o.refinement === callback
    @test o.convergence == ApproximationOptions(; convergence="classic").convergence
    @test o.extrapolate && !o.sample_test
    @test ApproximationOptions(Chebyshev2, chebfunpref_getFactoryDefaults().techPrefs).fixed_length === nothing
    @test ApproximationOptions(Chebyshev2, MStruct()).rtol === 2.0^-52
    ChebfunCore.lastwarn("", "")
    ApproximationOptions(Chebyshev2, MStruct(unrecognized=1))
    @test ChebfunCore.lastwarn()[2] == "CHEBFUN:CHEBTECH:techPref:unknownPref"
    @test_throws ArgumentError ExecutionOptions(; threading=:invalid)
end

@testset "mixed technology overrides" begin
    p = chebfunpref(MStruct(tech=TrigTech, minSamples=33, sampleTest=false))
    for legacy in (p, p.techPrefs)
        o = @test_logs ApproximationOptions(Chebyshev2, legacy, MStruct(useTurbo=true, minSamples=65))
        @test o.turbo && !o.sample_test
        @test o.min_samples == 65 && o.max_length == 65536
        @test_logs (:warn, r"'gridType'.*CHEBFUN:CHEBTECH:techPref:unknownPref") ApproximationOptions(
            Chebyshev2, legacy, MStruct(gridType=1))
    end

    o = @test_logs (:warn, r"'useTurbo'.*CHEBFUN:TRIGTECH:techPref:unknownPref") ApproximationOptions(
        TrigTech, MStruct(), MStruct(useTurbo=true))
    @test !o.turbo

    p = chebfunpref(MStruct(tech=ChebTech2, useTurbo=true, minSamples=33))
    for legacy in (p, p.techPrefs)
        inherited = @test_logs ApproximationOptions(TrigTech, legacy)
        @test !inherited.turbo && inherited.min_samples == 33
        o = @test_logs ApproximationOptions(TrigTech, legacy, MStruct(minSamples=65))
        @test !o.turbo && o.min_samples == 65
    end
end

@testset "legacy preference snapshots" begin
    @test ApproximationOptions(Chebyshev2, MStruct(happinessCheck="standardCheck")).convergence ===
          ChebfunCore.standardCheck
    defaults = chebfunpref()
    original = [1e-9, 1e-8]
    try
        chebfunpref_setDefaults(:chebfuneps, original)
        p = chebfunpref()
        original[1] = 1
        p.chebfuneps[2] = 2
        @test ApproximationOptions(Chebyshev2, chebfunpref()).rtol == [1e-9, 1e-8]
    finally
        chebfunpref_setDefaults(defaults)
    end
end
