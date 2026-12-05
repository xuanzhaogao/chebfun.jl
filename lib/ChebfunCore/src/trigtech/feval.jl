# Evaluation and simple queries of @trigtech.
# (Ported from @trigtech/{horner,feval,get,points,vscale,length,size,isempty,
#  isreal,isequal,isfinite,isinf,isnan,iszero,normest,sample}.m)

# ---------------------------------------------------------------- horner -----

"""exp(1i*c*x) computed as MATLAB does for real or complex x."""
_tt_expi(c::Float64, x::Real) = cis(c * x)
_tt_expi(c::Float64, x::Complex) = exp(complex(0.0, c) * x)

"""
    horner(TrigTech, x, c, isReal=false)

Port of the static method `trigtech.horner`: evaluate the trigonometric
expansion(s) with coefficients `c` (n x m) at the points `x` (a column).
Uses real arithmetic (cosine/sine series) when all columns are real.
Returns a length(x) x m Matrix.
"""
function horner(::Type{TrigTech}, x::AbstractVecOrMat, c::AbstractVecOrMat, isReal = false)
    if x isa AbstractMatrix && size(x, 2) > 1
        cheb_warn("CHEBFUN:TRIGTECH:horner:xDim", "Evaluation points should be a column vector.")
    end
    x = vec(x)
    c = c isa AbstractVector ? reshape(c, :, 1) : c
    m = size(c, 2)
    if all(isReal)
        # horner_scl_real / horner_vec_real
        T = promote_type(eltype(x), real(eltype(c)), Float64)
        y = Matrix{T}(undef, length(x), m)
        return _trigtech_legacy_horner!(_tt_horner_real!, y, x, c)
    end
    # horner_scl_cmplx / horner_vec_cmplx
    N = size(c, 1)
    if N == 1
        y = ones(length(x)) * transpose(c[1, :])
    else
        T = promote_type(ComplexF64, eltype(x), eltype(c))
        y = Matrix{T}(undef, length(x), m)
        _trigtech_legacy_horner!(_tt_horner_cmplx!, y, x, c)
    end
    if m > 1
        y = _tt_realcols(y, isReal isa Bool ? [isReal] : isReal)
    end
    return y
end

function _trigtech_legacy_horner!(worker::F, y, x, c) where {F}
    n = length(x)
    budget = _execution_budget(ExecutionOptions())
    chunks = eltype(x) === Float64 && n >= 16384 ?
        min(budget, n ÷ 4096, length(y) * size(c, 1) ÷ 524288) : 1
    if chunks <= 1
        return _trigtech_legacy_horner_chunk!(worker, y, x, c, eachindex(x))
    end
    @sync for i in 1:chunks
        pts = (fld((i-1)*n, chunks)+1):fld(i*n, chunks)
        Threads.@spawn _trigtech_legacy_horner_chunk!(worker, y, x, c, pts)
    end
    return y
end

function _trigtech_legacy_horner_chunk!(worker::F, y, x, c, pts) where {F}
    for j in axes(c, 2)
        worker(view(y, :, j), x, view(c, :, j), pts)
    end
    return y
end

# Keep the column entry points used by the compatibility facade.
function _tt_horner_cmplx(x::AbstractVector, c::AbstractVector)
    T = promote_type(ComplexF64, eltype(x), eltype(c))
    return _tt_horner_cmplx!(Vector{T}(undef, length(x)), x, c, eachindex(x))
end

function _tt_horner_real(x::AbstractVector, c::AbstractVector)
    T = promote_type(eltype(x), Float64)
    return _tt_horner_real!(Vector{T}(undef, length(x)), x, c, eachindex(x))
end

function _tt_horner_cmplx!(q, x, c, pts)
    N = length(c)
    T = eltype(q)
    c1 = c[1]
    @inbounds for i in pts
        xi = x[i]
        z = _tt_expi(Float64(pi), xi)
        qi = T(c[N])
        for j in (N-1):-1:2
            qi = c[j] + z * qi
        end
        if isodd(N)
            qi = _tt_expi(-pi * (N - 1) / 2, xi) * (c1 + z * qi)
        else
            qi = _tt_expi(-pi * (N / 2 - 1), xi) * qi + cos(N / 2 * pi * xi) * c1
        end
        q[i] = qi
    end
    return q
end

function _tt_horner_real!(q, x, c, pts)
    N = length(c)
    n = ceil(Int, (N + 1) / 2)
    cc = c[n:-1:1]
    a = Vector{Float64}(real.(cc))
    b = Vector{Float64}(imag.(cc))
    if iseven(N)
        a[n] = a[n] / 2
        b[n] = 0.0
    end
    T = promote_type(eltype(x), Float64)
    if N == 1
        view(q, pts) .= T(a[1])
        return q
    end
    @inbounds for i in pts
        u = cos(pi * x[i])
        v = sin(pi * x[i])
        co = T(a[n])
        si = T(b[n])
        for j in (n-1):-1:2
            temp = a[j] + u * co + v * si
            si = b[j] + u * si - v * co
            co = temp
        end
        q[i] = a[1] + 2 * (u * co + v * si)
    end
    return q
end

# ----------------------------------------------------------------- feval -----

"""
    feval(f::TrigTech, x)   /   f(x)

Port of @trigtech/feval.m (Horner's scheme).  For scalar-valued f the result
has the shape of x; for array-valued f and a column x it is length(x) x m,
for a matrix x it is [F_1(X) F_2(X) ...].
"""
function feval(f::TrigTech, x)
    isempty(f) && return Float64[]
    m = size(f, 2)
    allReal = all(f.isReal)
    if x isa Number
        y = horner(TrigTech, [x], f.coeffs, allReal)
        return m == 1 ? y[1] : y
    end
    sizex = size(x)
    ndimsx = ndims(x)
    y = horner(TrigTech, vec(x), f.coeffs, allReal)
    if m == 1
        x isa AbstractVector && return vec(y)
        return reshape(y, sizex)
    elseif x isa AbstractVector
        return y
    elseif ndimsx == 2 || sizex[2] > 1
        return reshape(y, sizex[1], m * length(x) ÷ sizex[1])
    end
    return y
end
(f::TrigTech)(x) = feval(f, x)

# ---------------------------------------------------------------- queries ----

Base.isempty(f::TrigTech) = isempty(f.values)
"""Number of values (port of @trigtech/length.m)."""
Base.length(f::TrigTech) = size(f.values, 1)
Base.size(f::TrigTech) = size(f.values)
Base.size(f::TrigTech, d::Integer) = size(f.values, d)
ishappy(f::TrigTech) = f.ishappy
"""Port of @trigtech/isreal.m: all columns real?"""
Base.isreal(f::TrigTech) = all(f.isReal)

"""Port of @trigtech/vscale.m (scalar 0 for empty, else a 1 x m row)."""
function vscale(f::TrigTech)
    c = f.coeffs
    if isempty(c)
        return 0.0
    elseif size(c, 1) == 1
        return abs.(c)
    end
    vals = coeffs2vals(TrigTech, c)
    return mmaximum(abs.(vals); dims = 1)
end

"""Port of @trigtech/normest.m."""
normest(f::TrigTech) = mmax(vscale(f))

"""Port of @trigtech/points.m."""
points(f::TrigTech) = trigpts(TrigTech, length(f))

"""Value at -1 as a 1 x m row (`get(f, :lval)` gives MATLAB's shape)."""
lval(f::TrigTech) = _tt_fevalmat(f, [-1.0])
"""Value at +1 as a 1 x m row."""
rval(f::TrigTech) = _tt_fevalmat(f, [1.0])

"""
    get(f::TrigTech, prop)

Port of @trigtech/get.m: prop in values, coeffs, ishappy, isReal, vscale,
points, lval, rval, tech.
"""
function get(f::TrigTech, prop::Union{Symbol,AbstractString})
    p = Symbol(prop)
    if p in (:values, :coeffs, :ishappy, :isReal)
        return getfield(f, p)
    elseif p === :vscale
        return vscale(f)
    elseif p === :points
        return points(f)
    elseif p === :lval
        return feval(f, -1.0)
    elseif p === :rval
        return feval(f, 1.0)
    elseif p === :tech
        return TrigTech
    end
    cheb_error("CHEBFUN:TRIGTECH:GET:proname",
               "Unknown property name '$prop' for object of type trigtech.")
end

"""Port of @trigtech/isequal.m (exact equality of sizes, values and coeffs)."""
function Base.isequal(f::TrigTech, g::TrigTech)
    size(f.coeffs) == size(g.coeffs) || return false
    length(f.values) == length(g.values) || return false
    return all(vec(f.values) .== vec(g.values)) && all(vec(f.coeffs) .== vec(g.coeffs))
end

"""Port of @trigtech/isfinite.m."""
Base.isfinite(f::TrigTech) = all(isfinite, f.values)
"""Port of @trigtech/isinf.m."""
Base.isinf(f::TrigTech) = any(isinf, f.values)
"""Port of @trigtech/isnan.m."""
Base.isnan(f::TrigTech) = any(isnan, f.values)

"""
    iszero(f::TrigTech)

Port of @trigtech/iszero.m: a 1 x m logical row, true for the columns whose
values are all zero (NaN values make a column nonzero).
"""
function Base.iszero(f::TrigTech)
    V = f.values
    out = reshape([!any(v -> !isnan(v) && v != 0, view(V, :, j)) for j in axes(V, 2)], 1, :)
    if any(out)
        out = out .& reshape([!any(isnan, view(V, :, j)) for j in axes(V, 2)], 1, :)
    end
    return out
end

"""
    values = sample(f::TrigTech, n=length(f))
    values, points = sample(f, n; nargout=2)

Port of @trigtech/sample.m: values of f on an n-point equispaced grid.
"""
function sample(f::TrigTech, n::Union{Nothing,Integer} = nothing; nargout::Int = 1)
    n = n === nothing ? length(f) : n
    if n == length(f)
        values = f.values
    else
        values = coeffs2vals(TrigTech, alias(TrigTech, f.coeffs, n))
    end
    nargout > 1 && return values, trigpts(TrigTech, n)
    return values
end

function Base.show(io::IO, f::TrigTech)
    if isempty(f)
        print(io, "empty trigtech")
        return
    end
    n, m = size(f.values)
    print(io, "trigtech (length $n", m > 1 ? ", $m columns" : "",
          f.ishappy ? ", happy)" : ", unhappy)")
end
