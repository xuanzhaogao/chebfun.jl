@testset "native Chebyshev roots and extrema" begin
    for F in (Chebyshev1, Chebyshev2), T in (Float64, ComplexF64, Float32, ComplexF32)
        p = from_coefficients(F, T[1/8, 0, 1/2])       # x^2 - 3/8
        exact = sqrt(3.0 / 8.0)
        @test (@inferred roots(p)) ≈ [-exact, exact] atol=4eps()
        @test (@inferred extrema(p)) == (-3/8, 5/8)
        @test (@inferred findmin(p)) == (-3/8, 0.0)
        @test (@inferred findmax(p)) == (5/8, -1.0)
        @test (@inferred minimum(p)) == -3/8
        @test (@inferred maximum(p)) == 5/8

        onecol = from_coefficients(F, reshape(coefficients(p), :, 1))
        @test only(@inferred roots(onecol)) ≈ [-exact, exact] atol=4eps()
        @test (@inferred extrema(onecol)) == ([-3/8], [5/8])
        @test (@inferred findmin(onecol)) == ([-3/8], [0.0])
        @test (@inferred findmax(onecol)) == ([5/8], [-1.0])

        c = T[0 2 0; 1 0 0; 0 0 0]
        f = from_coefficients(F, c)
        @test (@inferred roots(f)) == [[0.0], Float64[], [0.0]]
        @test (@inferred extrema(f)) == ([-1.0, 2.0, 0.0], [1.0, 2.0, 0.0])
        @test (@inferred findmin(f)) == ([-1.0, 2.0, 0.0], [-1.0, -1.0, -1.0])
        @test (@inferred findmax(f)) == ([1.0, 2.0, 0.0], [1.0, -1.0, -1.0])

        @test roots(from_coefficients(F, T[0])) == [0.0]
        @test isempty(roots(from_coefficients(F, T[1])))
        @test isempty(roots(from_coefficients(F, T[])))
        @test roots(from_coefficients(F, zeros(T, 0, 2))) == [Float64[], Float64[]]
        @test findmin(from_coefficients(F, T[2])) == (2.0, 0.0)

        if T <: Complex
            f = from_coefficients(F, T[1 + im, 2 + 2im])
            @test (@inferred roots(f)) == [-0.5]
            @test_throws DomainError extrema(f)
        end
    end

    for F in (Chebyshev1, Chebyshev2), n in (96, 600)
        c = zeros(n + 1)
        c[end] = 1
        f = from_coefficients(F, c)
        expected = [-cospi((k - 0.5) / n) for k in 1:n]
        actual = roots(f)
        @test length(actual) == n
        # Use the oscillatory MATLAB roots test's per-root error bound
        # for subdivision and the LAPACK colleague eigensolves on [-1, 1].
        @test maximum(abs, actual - expected) < length(f) * eps()
        previous = set_threading!(false)
        try
            @test roots(f) == actual
        finally
            set_threading!(previous)
        end
        # Use a high-precision reference to verify the root abscissas independently.
        @test setprecision(BigFloat, 192) do
            maximum(abs(cos(n * acos(BigFloat(x)))) for x in actual) < 5e-11
        end
    end

    @testset "compatibility output layout" begin
        for F in (ChebTech1, ChebTech2)
            c = [1/8 2; 0 0; 1/2 0]
            f = ChebfunCore.make(F, ValsCoeffs(nothing, c))
            r = roots(f)
            @test size(r) == (2, 2)
            @test r[:, 1] ≈ [-sqrt(3/8), sqrt(3/8)] atol=4eps()
            @test all(isnan, r[:, 2])
            @test minandmax(f) == ([-3/8 2; 5/8 2], [0.0 -1.0; -1.0 -1.0])
            @test minandmax(F()) == (zeros(2, 0), zeros(2, 0))
            @test_throws MethodError minandmax(F(zeros(0, 1)))
            @test_throws MethodError minandmax(F(zeros(0, 2)))
        end
    end

    @testset "empty extrema" begin
        @test extrema(from_coefficients(Chebyshev2, zeros(0, 0))) == (Float64[], Float64[])
        @test_throws ArgumentError extrema(from_coefficients(Chebyshev2, Float64[]))
        @test_throws ArgumentError extrema(from_coefficients(Chebyshev2, zeros(0, 1)))
    end
end
