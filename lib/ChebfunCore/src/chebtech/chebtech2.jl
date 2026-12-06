# Static methods of @chebtech2 (Chebyshev points of the 2nd kind).

"""
    x = chebpts(ChebTech2, n)
    x, w, v, t = chebpts(ChebTech2, n; nargout=4)

Port of `chebtech2.chebpts`: the `n` Chebyshev points of the 2nd kind in
[-1, 1] (ascending), and optionally the Clenshaw-Curtis quadrature weights
`w` (a Vector, MATLAB row), the barycentric weights `v` and the angles `t`.
"""
function chebpts(::Type{ChebTech2}, n::Integer; nargout::Int = 1)
    if n == 0
        x = Float64[]; w = Float64[]; v = Float64[]; t = Float64[]
    elseif n == 1
        x = [0.0]; w = [2.0]; v = [1.0]; t = [pi / 2]
    else
        m = n - 1
        x = [sin(pi * k / (2 * m)) for k in (-m):2:m]   # (sine enforces symmetry)
        nargout <= 1 && return x
        w = quadwts(ChebTech2, n)
        v = nargout > 2 ? barywts(ChebTech2, n) : Float64[]
        t = nargout > 3 ? angles(ChebTech2, n) : Float64[]
    end
    nargout <= 1 && return x
    return x, w, v, t
end

"""Port of `chebtech2.barywts`: barycentric weights of the 2nd-kind points."""
function barywts(::Type{ChebTech2}, n::Integer)
    n == 0 && return Float64[]
    n == 1 && return [1.0]
    v = [ones(n - 1); 0.5]
    v[end-1:-2:1] .= -1
    v[1] = 0.5 * v[1]
    return v
end

"""Port of `chebtech2.quadwts`: Clenshaw-Curtis weights (a Vector)."""
function quadwts(::Type{ChebTech2}, n::Integer)
    n == 0 && return Float64[]
    n == 1 && return [2.0]
    c = 2 ./ [1.0; 1 .- (2:2:(n-1)) .^ 2]          # Exact integrals of T_k (even)
    c = [c; c[div(n, 2):-1:2]]                      # Mirror for DCT via FFT
    w = real.(_ifftvec(c))                          # Interior weights
    w = [w; 0.0]
    w[1] = w[1] / 2                                 # Boundary weights
    w[n] = w[1]
    return w
end

"""Port of `chebtech2.angles`: angles of the 2nd-kind points (`x = cos(t)`)."""
function angles(::Type{ChebTech2}, n::Integer)
    n == 0 && return Float64[]
    n == 1 && return [pi / 2]
    m = n - 1
    return collect(m:-1:0) .* pi ./ m
end

# The FFT workers read their input. Only nonstandard storage needs packing.
_chebtech2_fft_input(u::NumMat) = narrowreal(u)
_chebtech2_fft_input(u) = floatmat(u)

# The smooth mirrored lengths are the measured double-precision REDFT00
# crossover. Keep the Fourier formulas and the original MATLAB grouping
# for the other lengths and element layouts.
function _chebtech2_r2r(values::AbstractMatrix{T}, ::Val{true}, threading; chunking::Bool=true) where {T}
    n = size(values, 1)
    return _r2r_transform(values, FFTW.REDFT00, inv(real(T)(n-1)); first_output=0.5,
                          last_output=0.5, reverse_input=true, parity=:coefficients, threading, chunking)
end

_chebtech2_r2r(coeffs, ::Val{false}, threading; chunking::Bool=true) =
    _r2r_transform(coeffs, FFTW.REDFT00, 0.5; first_input=2, last_input=2,
                   reverse_output=true, parity=:values, threading, chunking)

_chebtech2_r2r_eligible(x, n) = n >= 4097 && ispow2(n-1) && size(x, 2) >= 4
_chebtech2_r2r_chunking(x, n) = length(x) >= 262144 || n >= 32769

# Match mmaxdim(abs.(values), 1) == 0, including NaN-only columns.
function _chebtech2_zero_max(values)
    saw_zero = false
    for value in values
        magnitude = abs(value)
        isnan(magnitude) && continue
        iszero(magnitude) || return false
        saw_zero = true
    end
    return saw_zero
end

function _chebtech2_reflection_zero(op, values)
    return map(eachcol(values)) do column
        _chebtech2_zero_max(op(a, b) for (a, b) in zip(column, Iterators.reverse(column)))
    end
end

"""
    coeffs = vals2coeffs(ChebTech2, values)

Port of `chebtech2.vals2coeffs`: values at 2nd-kind points -> Chebyshev
coefficients.  A Vector input gives a Vector.
"""
function vals2coeffs(::Type{ChebTech2}, values::AbstractMatrix)
    size(values, 1) <= 1 && return floatmat(values)
    return _chebtech_transform(ChebTech2, _chebtech2_fft_input(values), Val(true), _execution_threading())
end

function _chebtech_transform(::Type{ChebTech2}, values::Matrix{T}, ::Val{true}, threading;
                             r2r_chunking::Bool=true) where {T<:_R2RNumber}
    n = size(values, 1)
    n <= 1 && return values
    if T === Float64 && _chebtech2_r2r_eligible(values, n)
        native = _chebtech2_r2r(values, Val(true), threading;
                                chunking=r2r_chunking && _chebtech2_r2r_chunking(values, n))
        native === nothing || return native
    end
    isEven = _chebtech2_reflection_zero(-, values)
    isOdd = _chebtech2_reflection_zero(+, values)
    tmp = @views [values[n:-1:2, :]; values[1:n-1, :]]
    transform(x) = _chebtech_fftcols(x; inverse=true, matlab_batch=true, threading)
    R = real(T)
    real_input = isreal(values)
    imaginary_input = !real_input && isreal(im .* values)
    if real_input
        coeffs = real.(transform(tmp))
    elseif imaginary_input
        c = real.(transform(imag.(tmp)))
        coeffs = complex.(zero(R) .* c, c .+ zero(R))
    else
        coeffs = transform(tmp)
    end
    coeffs = coeffs[1:n, :]
    # Keep the cross term of MATLAB's scalar multiplication on imaginary data.
    scale = imaginary_input ? T(2) : 2
    @views coeffs[2:n-1, :] .= scale .* coeffs[2:n-1, :]
    coeffs[2:2:end, isEven] .= 0
    coeffs[1:2:end, isOdd] .= 0
    return narrowreal(coeffs)
end
vals2coeffs(T::Type{ChebTech2}, values::AbstractVector) = vec(vals2coeffs(T, reshape(values, :, 1)))
vals2coeffs(T::Type{ChebTech2}, values::Number) = values

"""
    values = coeffs2vals(ChebTech2, coeffs)

Port of `chebtech2.coeffs2vals`: Chebyshev coefficients -> values at
2nd-kind points.  A Vector input gives a Vector.
"""
function coeffs2vals(::Type{ChebTech2}, coeffs::AbstractMatrix)
    size(coeffs, 1) <= 1 && return floatmat(coeffs)
    return _chebtech_transform(ChebTech2, _chebtech2_fft_input(coeffs), Val(false), _execution_threading())
end

function _chebtech_transform(::Type{ChebTech2}, coeffs::Matrix{T}, ::Val{false}, threading;
                             r2r_chunking::Bool=true) where {T<:_R2RNumber}
    n = size(coeffs, 1)
    n <= 1 && return coeffs
    if T === Float64 && _chebtech2_r2r_eligible(coeffs, n)
        native = _chebtech2_r2r(coeffs, Val(false), threading;
                                chunking=r2r_chunking && _chebtech2_r2r_chunking(coeffs, n))
        native === nothing || return native
    end
    isEven = @views map(_chebtech2_zero_max, eachcol(coeffs[2:2:end, :]))
    isOdd = @views map(_chebtech2_zero_max, eachcol(coeffs[1:2:end, :]))
    coeffs = copy(coeffs)
    @views coeffs[2:n-1, :] ./= 2
    tmp = @views [coeffs; coeffs[n-1:-1:2, :]]
    transform(x) = _chebtech_fftcols(x; matlab_batch=true, threading)
    if isreal(coeffs)
        values = real.(transform(tmp))
    elseif isreal(im .* coeffs)
        values = im .* real.(transform(imag.(tmp)))
    else
        values = transform(tmp)
    end
    values = values[n:-1:1, :]
    values[:, isEven] = (values[:, isEven] .+ flipud(values[:, isEven])) ./ 2
    values[:, isOdd] = (values[:, isOdd] .- flipud(values[:, isOdd])) ./ 2
    return narrowreal(values)
end
coeffs2vals(T::Type{ChebTech2}, coeffs::AbstractVector) = vec(coeffs2vals(T, reshape(coeffs, :, 1)))
coeffs2vals(T::Type{ChebTech2}, coeffs::Number) = coeffs

# Port of the subfunctions of @chebtech2/refine.m.
Base.@nospecializeinfer function _refineResampling(::Type{ChebTech2}, @nospecialize(op), values, pref)
    n, giveUp = _resamplingSize(values, pref)
    giveUp && return values, true
    x = chebpts(ChebTech2, n)
    if pref.extrapolate
        valuesTemp = evalop(op, x[2:n-1])
        nans = fill(NaN, 1, size(valuesTemp, 2))
        values = [nans; valuesTemp; nans]
    else
        values = evalop(op, x)
    end
    return values, false
end

Base.@nospecializeinfer function _refineNested(::Type{ChebTech2}, @nospecialize(op), values, pref)
    if isempty(values)
        # We're just starting out:
        return _refineResampling(ChebTech2, op, values, pref)
    end
    # Compute new n by doubling (we must do this when not using resampling).
    n = 2 * size(values, 1) - 1
    if n > pref.maxLength
        # Don't exceed maxLength.
        return values, true
    end
    # 2nd-kind Chebyshev grid:
    x = chebpts(ChebTech2, n)
    # Take every 2nd entry:
    x = x[2:2:end-1]
    newvals = evalop(op, x)
    T = promote_type(eltype(values), eltype(newvals))
    out = Matrix{T}(undef, n, size(newvals, 2))
    out[1:2:n, :] = values
    out[2:2:end-1, :] = newvals
    return out, false
end

"""
    alias(ChebTech2, coeffs, m)

Port of `chebtech2.alias`: alias the Chebyshev coefficients `coeffs` to
length `m` (as if sampled on `m` 2nd-kind points), or pad with zeros.
"""
function alias(::Type{ChebTech2}, coeffs::AbstractMatrix, m::Integer)
    n = size(coeffs, 1)
    if m > n
        return [coeffs; zeros(eltype(coeffs), m - n, size(coeffs, 2))]
    end
    coeffs = copy(floatmat(coeffs))
    if m == 1
        e = ones(1, cld(n, 2))
        e[2:2:end] .= -1
        return e * coeffs[1:2:end, :]
    elseif m > n / 2
        j = collect((m+1):n)
        k = abs.(mod.(j .+ m .- 3, 2m - 2) .- m .+ 2) .+ 1
        coeffs[k, :] = coeffs[k, :] .+ coeffs[j, :]
    else
        for j in (m+1):n
            k = abs(mod(j + m - 3, 2m - 2) - m + 2) + 1
            coeffs[k, :] = coeffs[k, :] .+ coeffs[j, :]
        end
    end
    return coeffs[1:m, :]
end
alias(T::Type{ChebTech2}, coeffs::AbstractVector, m::Integer) = vec(alias(T, reshape(coeffs, :, 1), m))

"""Port of `chebtech2.bary`: barycentric evaluation of values at 2nd-kind points."""
function bary(::Type{ChebTech2}, x, fvals)
    n = size(fvals, 1)
    return bary(x, fvals, chebpts(ChebTech2, n), barywts(ChebTech2, n))
end
# (Disambiguation with the generic bary(x, fvals, xk, vk) signature.)
bary(T::Type{ChebTech2}, x::AbstractVecOrMat, fvals) = invoke(bary, Tuple{Type{ChebTech2},Any,Any}, T, x, fvals)
bary(T::Type{ChebTech2}, x::AbstractVecOrMat, fvals::AbstractVecOrMat) =
    invoke(bary, Tuple{Type{ChebTech2},Any,Any}, T, x, fvals)

"""
    tensorGrid(ChebTech2, N, dom)

Port of `chebtech2.tensorGrid` (see `tensorGrid(ChebTech1, ...)`).
"""
tensorGrid(::Type{ChebTech2}, N, dom) = _chebtech_tensorGrid(N, dom, m -> chebpts(m[1], m[2]))
