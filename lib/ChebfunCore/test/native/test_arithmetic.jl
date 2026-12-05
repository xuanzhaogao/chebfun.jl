function test_native_arithmetic(F, ::Type{T}) where {T}
    R = real(T)
    c = T[1, 2, 1//4]
    d = T[3, 1//4]
    if T <: Complex
        c[2] += im
        d[2] -= im/8
    end
    f = from_coefficients(F, c; vscale=R(34), epslevel=eps(R))
    g = from_coefficients(F, d; ishappy=false)
    x = range(-one(R), one(R); length=33)
    tol = 16eps(R)

    h = @inferred f + g
    @test coefficients(h) == c + [d; zero(T)]
    @test !ishappy(h) && h.epslevel === nothing
    @test vscale(h) == maximum(abs, samplevalues(h))
    @test coefficients(@inferred(f - g)) == c - [d; zero(T)]
    @test coefficients(@inferred(-f)) == -c
    @test coefficients(@inferred(f + 2)) == [c[1]+2; c[2:end]]
    @test coefficients(@inferred(2 - f)) == [2-c[1]; -c[2:end]]
    @test coefficients(@inferred(f * 2)) == 2c
    @test coefficients(@inferred(f / 2)) == c ./ 2
    @test coefficients(f) == c
    @test vscale(f) == R(34) && f.epslevel == eps(R)
    @test coefficients(f .+ g .- 2) == [c[1]+d[1]-2; c[2]+d[2]; c[3]]

    product = @inferred(f .* g)
    quotient = @inferred(f ./ g)
    reciprocal = @inferred(2 ./ g)
    @test eltype(product) === eltype(quotient) === eltype(reciprocal) === T
    @test length(product) == length(f) + length(g) - 1
    @test !ishappy(product) && product.epslevel === nothing
    @test length(quotient) > length(f)
    @test quotient(x) ≈ f(x) ./ g(x) rtol=tol
    @test reciprocal(x) ≈ 2 ./ g(x) rtol=tol
    setprecision(160) do
        xb = BigFloat.([-1, -0.73, -0.01, 0.36, 1])
        @test product(xb) ≈ f(xb) .* g(xb) rtol=tol
    end

    onecol = from_coefficients(F, reshape(c, :, 1))
    many = from_coefficients(F, [d 2d])
    @test coefficients(@inferred(onecol + g)) == reshape(c + [d; zero(T)], :, 1)
    @test (@inferred(onecol .* g))(x) ≈ reshape(product(x), :, 1) rtol=tol
    @test (@inferred(onecol ./ g))(x) ≈ reshape(quotient(x), :, 1) rtol=tol
    @test (@inferred(f .* many))(x) ≈ [product(x) 2product(x)] rtol=tol
    @test (@inferred(f ./ many))(x) ≈ [quotient(x) quotient(x)./2] rtol=tol
    @test_throws DimensionMismatch many + from_coefficients(F, [d d d])
    @test_throws DimensionMismatch many .* from_coefficients(F, [d d d])
    @test_throws DimensionMismatch many ./ from_coefficients(F, [d d d])

    square = from_coefficients(F, T[1, 1])
    @test minimum(real, samplevalues(@inferred(square .* square))) >= 0
    @test length(f .* 0) == 1
    @test all(isnan, coefficients(f ./ 0))
    empty_series = from_coefficients(F, T[])
    @test length(empty_series + f) == 0
    @test length(empty_series .* f) == 0
    @test length(empty_series ./ f) == 0
    @test eltype(@inferred(f + Float64(0))) === promote_type(T, Float64)
    @test eltype(@inferred(f * ComplexF32(1, 1))) === promote_type(T, ComplexF32)
end

@testset "native arithmetic" begin
    for F in (Chebyshev1, Chebyshev2), T in (Float64, ComplexF64, Float32, ComplexF32)
        test_native_arithmetic(F, T)
    end
end

@testset "mixed-precision quotients sample in promoted precision" begin
    x = [-0.971, -0.715, -0.13, 0.345, 0.861]
    for F in (Chebyshev1, Chebyshev2)
        f = from_coefficients(F, [2.0, 0.25])
        g = from_coefficients(F, Float32[2, 0.25])
        for q in ((@inferred f ./ g), (@inferred g ./ f))
            @test eltype(q) === Float64
            @test ishappy(q) && length(q) == 1
            @test q(x) == ones(length(x))
        end
        q = @inferred 2.0 ./ g
        ref = 2.0 ./ f
        @test eltype(q) === Float64
        @test ishappy(q) && length(q) == length(ref)
        @test maximum(abs, q(x) - 2.0 ./ f(x)) <= 8eps()
    end
end

@testset "native product chopping bounds the discarded tail" begin
    setprecision(192) do
        x = BigFloat[-1, -0.75, 0, 0.375, 1]
        for F in (Chebyshev1, Chebyshev2), T in (Float32, ComplexF32)
            a = T <: Real ? T(1) : T(1 - 2im)
            f = from_coefficients(F, a .* Float32[1; fill(1f-5, 16)])
            g = from_coefficients(F, T[1, 0.01])
            p = @inferred(f .* g)
            @test eltype(p) === T
            @test maximum(abs, p(x) - f(x) .* g(x)) <= 8eps(Float32) * abs(a)
        end
    end
end

@testset "R2025a Chebyshev arithmetic" begin
    x = [-1.0, -0.73, -0.01, 0.36, 1.0]
    product = reinterpret(Float64, [0xc0007ffffffffffe, 0xbff3fec7a7c9de00,
        0x400181b078d92fb1, 0x4012f85a4f00ef12, 0x4025200000000000])
    ratios = (
        reinterpret(Float64, [0xbfd1745d1745d173, 0xbfc4268fafe5afca,
            0x3fcf2cbe50bdcd8c, 0x3fdfc9eab9835498, 0x3ff0000000000000]),
        reinterpret(Float64, [0xbfd1745d1745d174, 0xbfc4268fafe5afc7,
            0x3fcf2cbe50bdcd8e, 0x3fdfc9eab9835498, 0x3fefffffffffffff]))
    reciprocals = (
        reinterpret(Float64, [0x3fe745d1745d1746, 0x3fe6b7159454801e,
            0x3fe559e363b5b2b5, 0x3fe4b643ef6e300e, 0x3fe3b13b13b13b14]),
        reinterpret(Float64, [0x3fe745d1745d1745, 0x3fe6b7159454801e,
            0x3fe559e363b5b2b6, 0x3fe4b643ef6e300e, 0x3fe3b13b13b13b13]))

    for (i, (F, T)) in enumerate(((Chebyshev1, ChebTech1), (Chebyshev2, ChebTech2)))
        a, b = [1.0, 2.0, 0.25], [3.0, 0.25]
        f, g = from_coefficients(F, a), from_coefficients(F, b)
        flegacy, glegacy = T(a), T(b)
        for (fitted, expected, n) in ((f .* g, product, 4),
                                      (f ./ g, ratios[i], 13),
                                      (2 ./ g, reciprocals[i], 12))
            @test length(fitted) == n
            @test maximum(abs, fitted(x) - expected) <= 8eps() * maximum(abs, expected)
        end
        # An explicit legacy preference still follows compose with its own
        # refinement callback. It gives the same coefficient results here.
        pref = ChebfunCore.techPref(T)
        for (numerator, denominator) in ((flegacy, glegacy), (2.0, glegacy),
                                         (T(complex.(a, a)), glegacy))
            fitted = numerator ./ denominator
            compat = rdivide(numerator, denominator, pref)
            @test fitted.ishappy == compat.ishappy
            @test fitted.coeffs == compat.coeffs
        end
    end
end
