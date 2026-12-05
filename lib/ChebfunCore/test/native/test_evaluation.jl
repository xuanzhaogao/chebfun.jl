@testset "evaluation precision and execution" begin
    serial = ExecutionOptions(; threading=:serial)
    f = from_coefficients(Chebyshev2, Float32[1, 2, -1])
    g = from_coefficients(Chebyshev2, Float64[1, 2, -1])
    @test (@inferred f([0.5])) isa Vector{Float64}
    @test (@inferred g(Float32[0.5])) isa Vector{Float64}
    @test (@inferred f([1, 0])) isa Vector{Float32}
    @test (@inferred g(0.2f0im)) isa ComplexF64

    c = [complex(sin(k), cos(k)) / k^2 for k in 1:129]
    h = from_coefficients(Chebyshev2, c)
    x = setprecision(160) do
        [big"-0.999999999999", big"0.143" + big"0.012" * im, big"1.0000001"]
    end
    got = setprecision(160) do
        @inferred h(x)
    end
    ref = setprecision(320) do
        [sum(Complex{BigFloat}(a) * cos((k-1) * acos(Complex{BigFloat}(t)))
             for (k, a) in enumerate(c)) for t in x]
    end
    @test maximum(abs, got - ref) < BigFloat(2)^(-140)

    pts = collect(range(-1, 1; length=32_768))
    coefficients = hcat(real(c), imag(c))
    p = from_coefficients(Chebyshev1, coefficients)
    y = Matrix{Float64}(undef, length(pts), 2)
    evaluate!(y, p, pts; execution=serial)
    @test y == p(pts)
    ws = ClenshawWorkspace(Float64)
    @test evaluate!(similar(y), p, pts; workspace=ws, execution=serial) == y
    old = set_threading!(false)
    try
        @test p(pts) == y
    finally
        set_threading!(old)
    end
end

@testset "barycentric interpolation and chop" begin
    nodes = Float32[-1, 0, 1]
    weights = Float32[0.5, -1, 0.5]
    x = Float32[-1, -0.5, 0, 0.25, 1]
    v = 1 .+ nodes.^2
    dest = similar(x)
    @test (@inferred barycentric!(dest, x, v, nodes, weights)) ≈ 1 .+ x.^2 rtol=8eps(Float32)
    @test dest[[1, 3, 5]] == v
    @test_throws ArgumentError barycentric!(x, x, v, nodes, weights)
    @test_throws DimensionMismatch barycentric!(dest, x, v[1:2], nodes, weights)
    coeffs = 10.0 .^ (-collect(1:50))
    @test (@inferred chop_index(coeffs)) == 18
    @test chop_index(coeffs; workspace=similar(coeffs)) == 18
    @test chop_index(ComplexF32.(coeffs)) ==
          ChebfunCore.standardChop(ComplexF32.(coeffs), eps(Float32))
end

@testset "evaluation near the legacy crossover" begin
    c = zeros(4001, 2)
    c[2, 1] = 1
    c[1, 2] = 1
    c[2, 2] = -0.25
    f = from_coefficients(Chebyshev2, c)
    x = collect(range(-1, 1; length=4001))
    x[end] = 1.5
    @test f(x) == hcat(x, 1 .- 0.25 .* x)
    z = complex.(x)
    z[2] = 0.3im
    @test f(z) == hcat(z, 1 .- 0.25 .* z)
    x[end] = NaN
    y = f(x)
    @test y[1:end-1, 1] == x[1:end-1]
    @test all(isnan, y[end, :])

    g = from_coefficients(Chebyshev1, [1.0, 2.0])
    @test evaluate!(Ref(0.0), g, 0.2)[] == g(0.2)
    @test evaluate!(fill(0.0), g, 0.2)[] == g(0.2)
    @test_throws ArgumentError evaluate!(Ref(g.coeffs, 1), g, 0.2)
end

@testset "barycentric execution" begin
    serial = ExecutionOptions(threading=:serial)
    nodes = chebpts(129)
    weights = ChebfunCore.barywts(ChebTech2, 129)
    values = hcat(sin.(nodes), 1 .+ im .* nodes.^2)
    points = vcat(nodes, collect(range(-1, 1; length=32768)))
    a = Matrix{ComplexF64}(undef, length(points), 2)
    b = similar(a)
    @test barycentric!(a, points, values, nodes, weights; execution=serial) ==
          barycentric!(b, points, values, nodes, weights)
    @test a[1:length(nodes), :] == values
    @test maximum(abs, a[:, 2] - (1 .+ im .* points.^2)) < 16eps()
end

@testset "barycentric precision and exact nodes" begin
    x = collect(range(0.125f0, 0.875f0; length=64))
    nodes = Float32[-1, 0, 1]
    weights = [0.5, -1, 0.5]
    values = [0.3, 2.0, -3.0]
    num = zeros(length(x))
    denom = zeros(length(x))
    for j in eachindex(nodes)
        term = weights[j] ./ (x .- nodes[j])
        num .+= term .* values[j]
        denom .+= term
    end
    @test bary(x, values, nodes, weights) == num ./ denom

    nodes = [0.0, Inf]
    values = [2.0, 3.0]
    weights = [1.0, 1.0]
    @test only(barycentric!(zeros(1), [Inf], values, nodes, weights)) == 3
    @test barycentric!(zeros(32), fill(Inf, 32), values, nodes, weights) == fill(3.0, 32)
end
