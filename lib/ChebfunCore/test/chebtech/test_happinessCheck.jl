# Port of tests/chebtech/test_happinessCheck.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, chebpts, coeffs2vals, happinessCheck, classicCheck, strictCheck, plateauCheck, normest
using ChebfunCore: ChebTech1, ChebTech2, chebtech1, chebtech2, feval, MStruct
using ChebfunCore: refine

@testset "Direct hooks receive the caller's samples" begin
    values = fill(complex(2.0, -0.0), 4, 1)
    function check(f, batch::Matrix{ComplexF64}, data, pref)
        @test batch === values
        return true, size(batch, 1)
    end
    function refine_hook(op, batch::Matrix{ComplexF64}, pref)
        @test batch === values
        return batch, true
    end
    for tech in (ChebTech1, ChebTech2)
        f = make(tech, real.(values))
        pref = techPref(tech, MStruct(happinessCheck=check, refinementFunction=refine_hook))
        @test happinessCheck(f, nothing, values, nothing, pref) == (true, 4)
        refined, give_up = refine(tech, identity, values, pref)
        @test give_up
        @test refined isa Matrix{Float64}
        @test refined == real.(values)
    end
end

@testset "Legacy hook rejection and terminal samples" begin
    for (tech, ctor, refined) in ((ChebTech1, chebtech1, 51), (ChebTech2, chebtech2, 33))
        sizes = Int[]
        function check(f, values, data, pref)
            push!(sizes, size(values, 1))
            return length(sizes) == 1 ? (false, nothing) : (true, 3)
        end
        f = ctor(x -> 1+x^2, nothing, MStruct(happinessCheck=check, sampleTest=false))
        @test sizes == [17, refined]
        @test f.ishappy
        @test feval(f, 0.25) ≈ 1.0625 atol=8eps()
    end
    function refine_last(op, previous, pref)
        x = chebpts(ChebTech2, 17)
        return isempty(previous) ? (1 .+ x.^2, false) : (10 .+ x.^2, true)
    end
    f = chebtech2(identity, nothing, MStruct(refinementFunction=refine_last,
        happinessCheck=(args...) -> (false, nothing), extrapolate=true))
    @test !f.ishappy
    @test feval(f, 0.25) ≈ 10.0625 atol=8eps(10.0625)
end

@testset "Legacy cutoff preserves the fit retained by a happiness hook" begin
    for tech in (ChebTech1, ChebTech2)
        retained = Ref{tech}()
        function check(f, values, data, pref)
            size(values, 1) < 3 && return false, size(values, 1)
            retained[] = f
            return true, 2
        end
        pref = MStruct(minSamples=1, refinementFunction="resampling",
                       sampleTest=false, happinessCheck=check)
        f = make(tech, x -> 1 + x^2, nothing, pref)
        @test f.ishappy && length(f) == 2
        @test f !== retained[]
        @test !retained[].ishappy && length(retained[]) == 3
        @test feval(retained[], 1.0) == 2.0
    end
end

@testset "Legacy happiness hook keeps the sample type through extrapolation" begin
    for tech in (ChebTech1, ChebTech2), min_samples in (1, 2)
        sample_types = DataType[]
        function check(f, values, data, pref)
            push!(sample_types, typeof(values))
            @test all(==(2.0), values)
            return size(values, 1) >= 2, 2
        end
        pref = MStruct(minSamples=min_samples, refinementFunction="resampling",
                       sampleTest=false, happinessCheck=check)
        f = make(tech, x -> x > 0.6 ? complex(NaN, 1.0) : 2.0, nothing, pref)
        expected = min_samples == 1 ? [Matrix{Float64}, Matrix{ComplexF64}] : [Matrix{ComplexF64}]
        @test sample_types == expected
        @test f.ishappy && length(f) == 2
        @test f.coeffs isa Matrix{Float64}
    end
end

@testset "chebtech/happinessCheck" begin
    inputPref = techPref(ChebTech2)
    for (n, testclass) in enumerate((ChebTech1, ChebTech2))
        pref = copy(inputPref)

        # Set the tolerance:
        tol = 10 * pref.chebfuneps

        # Test on a scalar-valued function:
        x = chebpts(testclass, 33)
        f = x -> sin(x)
        g = make(testclass, f.(x))
        values = coeffs2vals(testclass, g.coeffs)
        ishappy, tail = happinessCheck(g, f, values, nothing, pref)
        @test tail == 14
        @test ishappy

        # Test on an array-valued function:
        f = x -> [sin(x), cos(x), exp(x)]
        g = make(testclass, [sin.(x) cos.(x) exp.(x)])
        values = coeffs2vals(testclass, g.coeffs)
        ishappy, tail = happinessCheck(g, f, values, nothing, pref)
        @test abs(tail - 15) < 2
        @test ishappy

        k = 32
        m = k / 2
        x = chebpts(testclass, k + 1)
        f = x -> cos((2 * k + m) * acos(x))

        # This should be happy, as aliasing fools the happiness test:
        pref.sampleTest = false
        g = make(testclass, f.(x))
        values = coeffs2vals(testclass, g.coeffs)
        ishappy, tail = happinessCheck(g, f, values, nothing, pref)
        if n == 1
            @test ishappy && tail == 15
        else
            @test ishappy && tail == 17
        end

        # This should be unhappy, as sampletest fixes things:
        pref.sampleTest = true
        g = make(testclass, f.(x))
        values = coeffs2vals(testclass, g.coeffs)
        ishappy, tail = happinessCheck(g, f, values, nothing, pref)
        @test !ishappy && tail == 33

        # g1 has a few coefficients that are small but not enough to satisfy
        # strictCheck, while g2 has just enough.  g1 will still pass with
        # classicCheck.
        pref.chebfuneps = 2.0^(-52)
        pref.happinessCheck = "strict"
        f = x -> sin(10 * (x - 0.1))

        g1 = make(testclass, f.(chebpts(testclass, 39)))
        values1 = coeffs2vals(testclass, g1.coeffs)
        ishappy1 = happinessCheck(g1, f, values1, nothing, pref)[1]

        g2 = make(testclass, f.(chebpts(testclass, 41)))
        values2 = coeffs2vals(testclass, g2.coeffs)
        ishappy2 = happinessCheck(g2, f, values2, nothing, pref)[1]

        pref.happinessCheck = "classic"
        ishappy3 = happinessCheck(g1, f, values1, nothing, pref)[1]

        @test !ishappy1 && ishappy2 && ishappy3

        # Test strictCheck with an array-valued input:
        pref.chebfuneps = 2.0^(-52)
        pref.happinessCheck = "strict"
        f = x -> [sin(10 * (x - 0.1)), exp(x)]
        F = x -> [sin.(10 .* (x .- 0.1)) exp.(x)]

        g1 = make(testclass, F(chebpts(testclass, 39)))
        values1 = coeffs2vals(testclass, g1.coeffs)
        ishappy1 = happinessCheck(g1, f, values1, nothing, pref)[1]

        g2 = make(testclass, F(chebpts(testclass, 41)))
        values2 = coeffs2vals(testclass, g2.coeffs)
        ishappy2 = happinessCheck(g2, f, values2, nothing, pref)[1]

        @test !ishappy1 && ishappy2

        # Retain the signed real cutoff when the fit uses complex storage.
        g = testclass()
        c = zeros(ComplexF64, 17, 2)
        c[1:2, :] = [1 1; 1 -2]
        setfield!(g, :coeffs, c)
        @test strictCheck(g, nothing, MStruct(vscale=[2.0 3.0]), pref) == (true, 2)

        # Test plateauCheck with an array-valued input:
        p = copy(pref)
        p.happinessCheck = classicCheck
        f1 = make(testclass, x -> [sin(x), cos(x)], nothing, p)
        p.happinessCheck = plateauCheck
        f2 = make(testclass, x -> [sin(x), cos(x)], nothing, p)
        @test normest(f1 - f2) < 10 * eps()
    end
end
