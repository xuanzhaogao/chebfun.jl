# Cache the small constructor and numerical paths used by this package.
@setup_workload begin
    vals = reshape([1.0, 0.0, -1.0], :, 1)
    @compile_workload begin
        chebtech1(cos)
        chebtech2(vals, MStruct())
        chebpts(17; nargout=2)
        legpts(64; nargout=2)
        nodes(ChebyshevGrid{2}(), 17)

        for v in (vec(vals), hcat(vals, reverse(vals)), complex.(vals, reverse(vals)))
            ChebfunCore.vals2coeffs(ChebTech1, v)
            ChebfunCore.coeffs2vals(ChebTech1, v)
            for kind in 1:4
                chebfun_dct(v, kind)
                chebfun_idct(v, kind)
                chebfun_dst(v, kind)
                chebfun_idst(v, kind)
            end
        end
        ChebfunCore.vals2coeffs(ChebTech2, vals)
        ChebfunCore.coeffs2vals(ChebTech2, vals)
        feval(ChebTech2(vals), 0.25)
        x = collect(range(-1.0, 1.0; length=32))
        c = [1.0, 2.0, 3.0, 0.0, 1.0, 0.0, 1.0, 2.0, 0.0]
        for family in (Chebyshev1, Chebyshev2)
            f = from_coefficients(family, c)
            g = from_values(family, hcat(c, c))
            f(x[1])
            g(x[1])
            f(x)
            evaluate!(Matrix{Float64}(undef, length(x), 2), g, x)
            samplevalues(g)
            a = approximate(family, sin)
            a + a
            a - 0.25
            2 * a
            a / 2
            a .* a
            diff(f)
            cumsum(g)
            sum(f)
            sum(g)
            ChebfunCore.norm(g)
            roots(a)
            findmax(f)

            z = from_values(family, complex.(c, reverse(c)))
            samplevalues(z)
            z(x)
        end
        approximate(Chebyshev2, sin; value_type=Float32)
        periodic = approximate(FourierSeries, cospi)
        samplevalues(periodic)
        periodic([0.125, 0.25])
        mixed = from_values(FourierSeries, ComplexF32[1 im; 0 1; -1 -im; 0 -1])
        samplevalues(mixed)
        mixed(Float32[0.125, 0.25])

        a = approximate(Chebyshev2, cos; value_type=Float64)
        a ./ (2 + a)
        chebtech2(cos)
        chebtech2(cos, MStruct(_chebfun_value_type=Float64), techPref(ChebTech2))
        quadrature(JacobiGrid(0.25, 0.75), 42)
        # The selectors infer only the chosen rule. Retain the first-call
        # coverage of the default regimes with small representative inputs.
        jacpts(20, 0.25, 0.75, "ASY"; nargout=2)
        jacpts(99, 0.1, 2.0; nargout=2)
        jacpts(101, 0.25, 0.75; nargout=2)
        chop_index(zeros(17))
        barycentric!(Vector{Float64}(undef, 3), [-0.8, 0.0, 0.5],
                     [1.0, 0.0, 1.0], [-1.0, 0.0, 1.0], [0.5, -1.0, 0.5])
        hermpts(20; nargout=2)
        hermpts(21; nargout=2)
        hermpts(200; nargout=2)
        lagpts(32; nargout=2)
        lagpts(32, "GW"; nargout=2)
        lagpts(32, "GLR"; nargout=2)
        # First order using the Riemann–Hilbert branch.
        lagpts(3000; nargout=2)
        diffmat(17)
        k = collect(0.0:31.0)
        chebfun_nufft(cis.(k ./ 5), k .+ 0.1 .* sin.(k), 1)
    end

    # SphereFun and TrigTech both use the real and complex batched transforms.
    for T in (Float64, ComplexF64)
        precompile(_trigtech_legacy_vals2coeffs, (Matrix{T},))
        precompile(_trigtech_legacy_coeffs2vals, (Matrix{T},))
    end

    # Dynamic options in the 1D and multivariate constructors dispatch to
    # these array operations. Cache their signatures here so the packages
    # using Core can reuse the compiled code.
    precompile(mtrue, (Bool,))
    precompile(mround, (Int,))
    precompile(mmaximum, (Vector{Float64},))
    precompile(mmaxdim, (Matrix{Float64}, Int))
    precompile(isfield, (MStruct, Symbol))
    precompile(setproperty!, (MStruct, Symbol, Float64))
    precompile(isnumeric_op, (Matrix{Float64},))
    precompile(chebtech2, (Matrix{Float64}, MStruct))
    precompile(chebpts, (Type{ChebTech2}, Int))
    precompile(techPref, (Type{ChebTech2},))

    v = vec(vals)
    difference = Broadcast.broadcasted(-, v, v)
    precompile(Broadcast.broadcasted, (Type{Float64}, Vector{Float64}))
    precompile(Broadcast.broadcasted, (typeof(isnan), Matrix{Float64}))
    precompile(Broadcast.broadcasted, (typeof(-), Vector{Float64}, Vector{Float64}))
    precompile(Broadcast.broadcasted, (typeof(abs), typeof(difference)))
    precompile(Broadcast.materialize, (typeof(Broadcast.broadcasted(Float64, v)),))
    precompile(Broadcast.materialize, (typeof(Broadcast.broadcasted(isnan, vals)),))
    precompile(collect, (Vector{Float64},))
    precompile(reshape, (Vector{Float64}, Tuple{Colon, Int}))
    precompile(all, (BitVector,))
    precompile(maximum, (Vector{Float64},))
    precompile(transpose, (Matrix{Float64},))
    precompile(*, (Matrix{Float64}, Vector{Float64}))
    precompile(hcat, (Vector{Float64}, Vector{Float64}))
    precompile(hcat, (Matrix{Any}, Matrix{Any}))
    precompile(Matrix{Any}, (UndefInitializer, Int, Int))
    precompile(setindex!, (Matrix{Any}, Any, Int))
    precompile(fill, (Float64, Tuple{Int, Int}))

    # Julia uses this helper when storing matrix and vector comprehensions.
    @static if isdefined(Base, :_array_for_inner)
        precompile(Base._array_for_inner, (Type{Float64}, Base.HasShape{1}, Tuple{Base.OneTo{Int}}))
        precompile(Base._array_for_inner, (Type{Float64}, Base.HasShape{2}, Tuple{Base.OneTo{Int}, Base.OneTo{Int}}))
    end
end
