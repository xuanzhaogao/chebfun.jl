# Cache the small constructor and numerical paths used by this package.
@setup_workload begin
    vals = reshape([1.0, 0.0, -1.0], :, 1)
    @compile_workload begin
        chebtech1(cos)
        trigtech(cospi)
        chebtech2(vals, MStruct())
        chebpts(17; nargout=2)
        legpts(64; nargout=2)
        jacpts(42, 0.25, 0.75; nargout=2)
        jacpts(256, 0.25, 0.75; nargout=2)
        nodes(ChebyshevGrid{2}(), 17)
        quadrature(LegendreGrid(), 64)
        quadrature(JacobiGrid(0.25, 0.75), 42)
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
