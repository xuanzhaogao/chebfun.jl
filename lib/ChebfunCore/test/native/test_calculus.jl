function test_native_calculus(F, ::Type{T}) where {T}
    R = real(T)
    a = T <: Real ? T(2) : T(2 + im)
    c = T[1, a, -1]
    x = R[-1, -0.7, -0.25, 0.6, 1]
    f = from_coefficients(F, c; vscale=R(100), epslevel=eps(R))
    g = from_coefficients(F, hcat(c, 2 .* c))
    h = from_coefficients(F, reshape(c, :, 1))
    values = 2 .+ a .* x .- 2 .* x.^2
    derivative = a .- 4 .* x
    primitive = 2 .* (x .+ 1) .+ (a / 2) .* (x.^2 .- 1) .- (R(2) / 3) .* (x.^3 .+ 1)
    integral = T(8) / 3
    l2 = sqrt(R(64) / 15 + R(2) / 3 * abs2(a))

    @test (@inferred diff(f, 0)) === f
    df = @inferred diff(f)
    @test df(x) ≈ derivative rtol=8eps(R)
    @test (@inferred diff(f, 2))(x) == fill(T(-4), length(x))
    @test (@inferred diff(f, 3))(x) == zeros(T, length(x))
    @test_throws ArgumentError diff(f, -1)
    @test df.epslevel === nothing
    @test vscale(df) == vscale(from_coefficients(F, coefficients(df)))

    p = @inferred cumsum(f)
    @test p(x) ≈ primitive rtol=12eps(R)
    @test abs(p(R(-1))) < 8eps(R)
    @test diff(p)(x) ≈ values rtol=12eps(R)
    @test p.epslevel === nothing && p.ishappy
    @test eltype(p) === T
    @test (@inferred sum(f)) isa T
    @test sum(f) ≈ integral rtol=8eps(R)
    @test (@inferred norm(f)) isa R
    @test norm(f) ≈ l2 rtol=24eps(R)
    @test (@inferred norm(f, 2)) == norm(f)
    @test_throws ArgumentError norm(f, 1)

    @test (@inferred diff(g))(x) ≈ hcat(derivative, 2 .* derivative) rtol=8eps(R)
    @test (@inferred cumsum(g))(x) ≈ hcat(primitive, 2 .* primitive) rtol=12eps(R)
    @test (@inferred sum(g)) ≈ [integral, 2integral] rtol=8eps(R)
    @test (@inferred norm(g)) ≈ sqrt(R(5)) * l2 rtol=24eps(R)
    @test size(coefficients(@inferred diff(h))) == (2, 1)
    @test size(coefficients(@inferred cumsum(h))) == (4, 1)
    @test (@inferred sum(h)) == [sum(f)]
    @test norm(h) == norm(f)

    empty = from_coefficients(F, T[])
    @test diff(empty) === cumsum(empty) === empty
    @test sum(empty) === zero(T)
    @test norm(empty) === zero(R)
end

@testset "native primitives retain small resolved modes" begin
    setprecision(192) do
        x = BigFloat[-1, -0.75, 0, 0.375, 1]
        for F in (Chebyshev1, Chebyshev2), T in (Float32, ComplexF32)
            a = T <: Real ? T(1) : T(1 - 2im)
            f = from_coefficients(F, a .* Float32[0; 1; fill(1f-5, 16)])
            df = diff(f)
            p = @inferred cumsum(df)
            @test length(p) == length(f)
            @test eltype(p) === T
            @test maximum(abs, p(x) - (f(x) .- f(x[1]))) <= 8eps(Float32) * abs(a)
            @test maximum(abs, diff(p)(x) - df(x)) <= 8eps(Float32) * abs(a)
        end
    end
end

@testset "native Chebyshev calculus" begin
    for F in (Chebyshev1, Chebyshev2), T in (Float32, Float64, ComplexF32, ComplexF64)
        @testset "$F / $T" begin
            test_native_calculus(F, T)
        end
    end

    # f = 2 + 2x - 2x² and 2f, stored as two legacy columns.
    for T in (ChebTech1, ChebTech2)
        f = T([1.0 2.0; 2.0 4.0; -1.0 -2.0], true)
        @test sum(f) ≈ [8/3 16/3] rtol=8eps()
        @test norm(f) ≈ sqrt(5 * (64/15 + 8/3)) rtol=24eps()
        @test sum(f, 2).coeffs == sum(f.coeffs; dims=2)
        @test diff(f, 1, 2).coeffs == Base.diff(f.coeffs; dims=2)
        @test cumsum(f, 2).coeffs == cumsum(f.coeffs; dims=2)
        @test isempty(diff(f, 2, 2))
    end

    # Chebyshev weights integrate degree 2k without cancellation from
    # evaluating a second, fitted approximation of T_k².
    for k in (16, 121, 1024)
        c = zeros(Float64, k+1)
        c[end] = 1
        for F in (Chebyshev1, Chebyshev2)
            f = from_coefficients(F, c)
            @test norm(f)^2 ≈ 1 + inv(1 - 4k^2) rtol=16eps()
        end
    end

    # Large equal and opposite moments surround fifteen unit moments.
    # A left-to-right sum loses them before the final cancellation.
    w = 2.0^54
    c = zeros(33)
    c[1] = w / 2
    c[33] = (32^2 - 1) * w / 2
    for k in 2:2:30
        c[k+1] = (1 - k^2) / 2
    end
    for T in (Float64, ComplexF64)
        coeffs = T <: Real ? c : complex.(c, -c)
        exact = T <: Real ? 15.0 : 15.0 - 15.0im
        @test sum(from_coefficients(Chebyshev2, coeffs)) == exact
        @test only(sum(ChebTech2(coeffs))) == exact
    end
end
