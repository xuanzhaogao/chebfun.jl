"""
    standardChop(coeffs, tol=chebfunpref().chebfuneps)

Port of standardChop.m (Aurentz & Trefethen, "Chopping a Chebyshev series").
Returns the cutoff index (1-based), the number of coefficients to keep.
"""
function standardChop(coeffs::AbstractVector, tol::Real=chebfunpref().chebfuneps)
    return _chebtech_chop_index(coeffs, tol, nothing, Float64)
end
standardChop(coeffs::AbstractMatrix, args...) = standardChop(vec(coeffs), args...)

"""
    chop_index(coeffs, tol=eps(real(eltype(coeffs))); workspace=nothing)

Find the last coefficient to retain using the standard Chebfun chopping
rule. An optional real vector of at least the coefficient count stores
the working envelope. For a matrix, return one cutoff per column.
"""
function chop_index(c::AbstractVector{T}, tol::Real=eps(real(T)); workspace=nothing) where {T<:_R2RNumber}
    R = real(T)
    Base.require_one_based_indexing(c)
    if workspace !== nothing
        workspace isa AbstractVector{R} || throw(ArgumentError("expected a $R envelope workspace"))
        length(workspace) >= length(c) || throw(DimensionMismatch("chop workspace is too short"))
        Base.require_one_based_indexing(workspace)
        Base.mightalias(c, workspace) && throw(ArgumentError("workspace aliases coefficients"))
    end
    return _chebtech_chop_index(c, R(tol), workspace, R)
end

function chop_index(c::AbstractMatrix{T}, tol::Real=eps(real(T)); workspace=nothing) where {T<:_R2RNumber}
    Base.require_one_based_indexing(c)
    work = workspace === nothing ? Vector{real(T)}(undef, size(c, 1)) : workspace
    Base.mightalias(c, work) && throw(ArgumentError("workspace aliases coefficients"))
    return [chop_index(col, tol; workspace=work) for col in eachcol(c)]
end

function _chebtech_chop_index(coeffs, tol, workspace, ::Type{R}) where {R}
    tol >= 1 && return 1
    n = length(coeffs)
    n < 17 && return n
    tail = float(abs(coeffs[end]))
    envelope = workspace === nothing ? Vector{typeof(tail)}(undef, n) : workspace
    envelope[n] = tail
    @inbounds for j in n-1:-1:1
        envelope[j] = max(abs(coeffs[j]), envelope[j+1])
    end
    scale = envelope[1]
    iszero(scale) && return 1
    @inbounds @simd for j in 1:n
        envelope[j] /= scale
    end

    plateauPoint = 0
    j2 = 0
    logtol = log(tol)
    @inbounds for j in 2:n
        j2 = Int(mround(1.25 * j + 5))
        j2 > n && return n
        e1, e2 = envelope[j], envelope[j2]
        r = 3 * (1 - log(e1) / logtol)
        if (e1 == 0) | (e2 / e1 > r)
            plateauPoint = j - 1
            break
        end
    end

    envelope[plateauPoint] == 0 && return plateauPoint
    floorlevel = tol^(R(7) / R(6))
    j3 = count(>=(floorlevel), view(envelope, 1:n))
    if j3 < j2
        j2 = j3 + 1
        envelope[j2] = floorlevel
    end
    # Match linspace's multiply-then-divide rounding and exact endpoint.
    slope = (-one(R) / R(3)) * log10(tol)
    best = log10(envelope[1]) + (j2 == 1 ? slope : zero(slope))
    d = 1
    @inbounds for j in 2:j2
        ramp = j == j2 ? slope : (j - 1) * slope / (j2 - 1)
        score = log10(envelope[j]) + ramp
        if score < best || (isnan(score) && !isnan(best))
            best = score
            d = j
        end
    end
    return max(d - 1, 1)
end
