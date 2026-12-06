# Arithmetic of @chebtech: plus, minus, uplus, uminus, times, rdivide,
# ldivide, mtimes, mrdivide, mldivide, power (ported from @chebtech/*.m),
# and the Julia operators with MATLAB meaning (+, -, * = mtimes, / = mrdivide,
# \ = mldivide; dotted operators go through src/compat/broadcast.jl).

const _NumOrArr = Union{Number,AbstractArray{<:Number}}

# MATLAB `any(A(:))` ignoring NaNs (MATLAB's any ignores NaN entries).
_anynz(A) = any(x -> x != 0 && !isnan(x), A)

# A numeric row argument (MATLAB 1 x m row vector).
_asrow(g::Number) = g
_asrow(g::AbstractVector) = rowmat(g)
_asrow(g::AbstractMatrix) = g

# ------------------------------------------------------------------- plus ----
"""
    plus(f, g)

Port of @chebtech/plus.m: `f + g` for chebtech objects and/or numbers (a 1 x m
row of numbers is added column-wise).  If the result is zero to machine
precision a zero chebtech is returned.  Empty arguments give an empty result.
"""
plus(f::ChebTech, g::ChebTech) = _chebtech_legacy_add(+, f, g)

function _chebtech_legacy_add(op, f, g)
    (isempty(f) || isempty(g)) && return typeof(f)()
    n = max(length(f), length(g))
    tol = 0.2 .* (eps() .* mmax(vscale(prolong(f, n)), vscale(prolong(g, n))))
    c = _chebtech_add_coefficients(op, f.coeffs, g.coeffs)
    happy = f.ishappy && g.ishappy
    if all(j -> all(x -> abs(x) < tol[1, j], view(c, :, j)), axes(c, 2))
        z = zeros(1, size(c, 2))
        out = make(typeof(f), z, MStruct(vscale=z))
        out.ishappy = happy
        return out
    end
    out = copy(f)
    _chebtech_set_arith_coeffs!(out, c)
    out.ishappy = happy
    return out
end

_chebtech_set_arith_coeffs!(f::ChebTech, c::NumMat) = setfield!(f, :coeffs, narrowreal(c))
_chebtech_set_arith_coeffs!(f::ChebTech, c) = setproperty!(f, :coeffs, c)

function _chebtech_arith_width(f, g)
    m, n = size(f, 2), size(g, 2)
    (m == n || m == 1 || n == 1) ||
        throw(DimensionMismatch("component counts must agree or be one"))
    return max(m, n)
end

function _chebtech_add_coefficients(op, f::AbstractMatrix{T}, g::AbstractMatrix{S}) where {T,S}
    nf, ng = size(f, 1), size(g, 1)
    m = _chebtech_arith_width(f, g)
    dest = Matrix{promote_type(T,S)}(undef, max(nf, ng), m)
    common = min(nf, ng)
    @inbounds for col in 1:m
        a = view(f, :, min(col, size(f, 2)))
        b = view(g, :, min(col, size(g, 2)))
        @simd for i in 1:common
            dest[i, col] = op(a[i], b[i])
        end
        @simd for i in common+1:nf
            dest[i, col] = op(a[i], zero(S))
        end
        @simd for i in common+1:ng
            dest[i, col] = op(zero(T), b[i])
        end
    end
    return dest
end

function _chebtech_shift_coefficients(op, c, scalar, ::Type{T}) where {T}
    dest = Matrix{T}(c)
    if size(dest, 1) > 0
        @inbounds for j in axes(dest, 2)
            dest[1, j] = op(dest[1, j], scalar)
        end
    end
    return dest
end

function plus(f::ChebTech, g::_NumOrArr)
    (isempty(f) || isempty(g)) && return typeof(f)()
    f = copy(f)
    g = _asrow(g)
    c = f.coeffs
    if size(g, 2) > 1 && size(c, 2) == 1
        c = repeat(c, 1, size(g, 2))
    end
    T = promote_type(eltype(c), eltype(g), Float64)
    if g isa Number
        _chebtech_set_arith_coeffs!(f, _chebtech_shift_coefficients(+, c, g, T))
    else
        c = Matrix{T}(c)
        c[1, :] = c[1:1, :] .+ g
        _chebtech_set_arith_coeffs!(f, c)
    end
    return f
end
plus(g::_NumOrArr, f::ChebTech) = plus(f, g)

"""Port of @chebtech/uplus.m."""
uplus(f::ChebTech) = f

"""Port of @chebtech/uminus.m."""
function uminus(f::ChebTech)
    f = copy(f)
    f.coeffs = -f.coeffs
    return f
end

"""Port of @chebtech/minus.m: `plus(f, uminus(g))`."""
minus(f::ChebTech, g::ChebTech) = _chebtech_legacy_add(-, f, g)
minus(f::ChebTech, g::_NumOrArr) = plus(f, -g)
minus(g::_NumOrArr, f::ChebTech) = plus(g, uminus(f))

+(f::ChebTech, g::ChebTech) = plus(f, g)
+(f::ChebTech, g::_NumOrArr) = plus(f, g)
+(g::_NumOrArr, f::ChebTech) = plus(g, f)
+(f::ChebTech) = uplus(f)
-(f::ChebTech) = uminus(f)
-(f::ChebTech, g::ChebTech) = minus(f, g)
-(f::ChebTech, g::_NumOrArr) = minus(f, g)
-(g::_NumOrArr, f::ChebTech) = minus(g, f)

# ------------------------------------------------------------------ times ----
"""
    times(f, g)

Port of @chebtech/times.m: pointwise product `f .* g` of chebtech objects
(computed in coefficient space by a DCT-based convolution, with a positivity
correction for `f .* f` and `conj(f) .* f`), or of a chebtech and numbers.
"""
function times(f::ChebTech, g::_NumOrArr, varargin...)
    (isempty(f) || isempty(g)) && return typeof(f)()
    f = copy(f)
    g = _asrow(g)
    multiplier = size(g, 2) > 1 ? g : (g isa Number ? g : g[1])
    c = _chebtech_mult_coefficients(f.coeffs, multiplier)
    _chebtech_set_arith_coeffs!(f, c)
    return f
end

function _chebtech_mult_coefficients(c, multiplier)
    dest = c .* multiplier
    if !isempty(dest) && !_anynz(dest)
        return 0 .* view(dest, 1:1, :)
    end
    return dest
end

times(g::_NumOrArr, f::ChebTech, varargin...) = times(f, g, varargin...)
function times(f::ChebTech, g::ChebTech, varargin...)
    (isempty(f) || isempty(g)) && return typeof(f)()
    if length(f) == 1
        return times(g, f.coeffs)
    elseif length(g) == 1
        return times(f, g.coeffs)
    end
    happy = f.ishappy && g.ishappy
    F = _chebtech_native_family(typeof(f))
    # Legacy coefficient fields can hold either real or complex matrices.
    # Compile the product for the storage actually present on this call.
    c = Base.inferencebarrier(_chebtech_product_coefficients)(
        F, f.coeffs, g.coeffs, happy, _execution_threading())
    f = copy(f)
    _chebtech_set_arith_coeffs!(f, c)
    f.ishappy = happy
    return f
end

function _chebtech_pad_columns(c::AbstractMatrix{T}, n, m) where {T}
    n == size(c, 1) && m == size(c, 2) && return c
    out = zeros(T, n, m)
    rows = min(size(c, 1), n)
    @inbounds for col in 1:m
        src = min(col, size(c, 2))
        copyto!(out, (col - 1) * n + 1, c, (src - 1) * size(c, 1) + 1, rows)
    end
    return out
end

function _chebtech_product_coefficients(family, f::AbstractMatrix{T}, g::AbstractMatrix{S},
                                        happy, threading; bound_tail=false) where {T,S}
    fn, gn = size(f, 1), size(g, 1)
    fn == 1 && return _chebtech_mult_coefficients(g, f)
    gn == 1 && return _chebtech_mult_coefficients(f, g)
    F, G, pos = _chebtech_prepare_product(f, g)
    c = narrowreal(_chebtech_product_transform(F, G, promote_type(T,S), threading))
    if happy
        c = _chebtech_simplified_coefficients(c; threading, bound_tail)
    end
    if pos
        values = abs.(_chebtech_series_transform(family, c, Val(false), threading))
        c = _chebtech_series_transform(family, values, Val(true), threading)
    end
    return c
end

function _chebtech_prepare_product(f, g)
    m, n = size(f, 2), size(g, 2)
    (m == n || m == 1 || n == 1) ||
        cheb_error("CHEBFUN:CHEBTECH:times:dim2", "Inner matrix dimensions must agree.")
    rows = size(f, 1) + size(g, 1) - 1
    F = _chebtech_pad_columns(f, rows, max(m, n))
    G = _chebtech_pad_columns(g, rows, max(m, n))
    pos = false
    if F == G
        pos = isreal(F)
    elseif all(i -> conj(F[i]) == G[i], eachindex(F, G))
        # MATLAB forms the square of G, then takes the magnitude of its
        # samples below. This preserves its simplification and positivity.
        F = conj.(F)
        pos = true
    end
    return F, G, pos
end

# Retain the compatibility helpers exposed through the umbrella package.
function _coeff_times_main(f::AbstractMatrix, g::AbstractMatrix)
    F, G, pos = _chebtech_prepare_product(f, g)
    return _coeff_times(F, G), pos
end

_coeff_times(f::AbstractMatrix, g::AbstractMatrix) =
    _chebtech_product_transform(f, g, Float64, _execution_threading())

# Multiplication in coefficient space is Toeplitz-plus-Hankel-plus-rank-one.
# Embed the scaled Chebyshev columns in circulants, then extract the first
# half of the inverse FFT after combining the symmetric frequency bins.
function _chebtech_circulant_coefficients(c::AbstractMatrix{T}) where {T}
    n, m = size(c)
    out = Matrix{T}(undef, 2n - 1, m)
    @inbounds for j in 1:m
        out[1, j] = 2 * c[1, j]
        @simd for i in 2:n
            out[i, j] = out[2n-i+1, j] = c[i, j]
        end
    end
    return out
end

function _chebtech_product_transform(f, g, ::Type{T}, threading) where {T}
    n = size(f, 1)
    xprime = _fftcols(_chebtech_circulant_coefficients(g); threading)
    aprime = _fftcols(_chebtech_circulant_coefficients(f); threading)
    spectrum = size(aprime) == size(xprime) ? (aprime .*= xprime) : aprime .* xprime
    transformed = _mifftcols(spectrum; threading)
    c = similar(transformed, n, size(transformed, 2))
    @inbounds for j in axes(c, 2)
        c[1, j] = 0.25 * transformed[1, j]
        @simd for i in 2:n
            c[i, j] = 0.25 * (transformed[i, j] + transformed[2n-i+1, j])
        end
    end
    return c
end

# A second-kind grid of length fn+gn-1 resolves the product exactly.
# Use the guarded native single-precision DCT for the same polynomial
# multiplication via samples, with its single-precision FFT fallback.
function _chebtech_product_transform(f, g, ::Type{T}, threading) where {T<:Union{Float32,ComplexF32}}
    v = _chebtech_series_transform(Chebyshev2, f, Val(false), threading)
    w = _chebtech_series_transform(Chebyshev2, g, Val(false), threading)
    return _chebtech_series_transform(Chebyshev2, v .* w, Val(true), threading)
end

# ---------------------------------------------------------------- rdivide ----
"""
    rdivide(f, c, pref)

Port of @chebtech/rdivide.m: `f ./ c`.  Division by a number or a 1 x m row
divides the coefficients (division by zero gives NaN); `f ./ g` and
`c ./ g` for chebtech `g` are computed by `compose`.
"""
function rdivide(f::ChebTech, c::_NumOrArr, pref = nothing)
    if !_isdouble(c)
        cheb_error("CHEBFUN:CHEBTECH:rdivide:chebtechRdivideUnknown",
                   "rdivide does not know how to divide a CHEBTECH and a $(_classname(c)).")
    end
    nr = c isa Number ? 1 : size(c, 1)
    nc = c isa Number ? 1 : (c isa AbstractVector ? 1 : size(c, 2))
    if nr > 1 || (length(c) > 1 && size(f.coeffs, 2) != nc)
        cheb_error("CHEBFUN:CHEBTECH:rdivide:size", "Matrix dimensions must agree.")
    end
    if !_anynz(c)
        # Division by zero gives NaN.
        return make(typeof(f), fill(NaN, 1, size(f, 2)))
    end
    f = copy(f)
    d = length(c) == 1 ? (c isa Number ? c : c[1]) : rowmat(c)
    _chebtech_set_arith_coeffs!(f, _chebtech_divide_coefficients(f.coeffs, d))
    return f
end

_chebtech_divide_coefficients(c, d::Number) = c ./ d
function _chebtech_divide_coefficients(c, row::AbstractMatrix)
    dest = c ./ row
    @inbounds for j in axes(dest, 2)
        iszero(row[1, j]) && fill!(view(dest, :, j), NaN)
    end
    return dest
end

function rdivide(f::ChebTech, c::ChebTech, pref = nothing)
    if pref === nothing && typeof(f) === typeof(c) && !isempty(f) && !isempty(c)
        return _chebtech_legacy_quotient(typeof(f), f.coeffs, c.coeffs, max(17, length(f), length(c)))
    end
    pref = pref === nothing ? techPref(f) : pref
    return compose(f, /, c, nothing, pref)
end
function rdivide(f::_NumOrArr, c::ChebTech, pref = nothing)
    if pref === nothing && f isa Union{Float64,ComplexF64,Int} && !isempty(c)
        return _chebtech_legacy_quotient(typeof(c), f, c.coeffs, max(17, length(c)))
    end
    pref = pref === nothing ? techPref(c) : pref
    fr = _asrow(f)
    op = VecOp(x -> fr ./ x)
    return compose(c, op, nothing, nothing, pref)
end
function rdivide(f::ChebTech, c, pref = nothing)
    cheb_error("CHEBFUN:CHEBTECH:rdivide:chebtechRdivideUnknown",
               "rdivide does not know how to divide a CHEBTECH and a $(_classname(c)).")
end

"""Port of @chebtech/ldivide.m: `f .\\ c = c ./ f`."""
ldivide(f::ChebTech, c, varargin...) = rdivide(c, f, varargin...)
ldivide(f::_NumOrArr, c::ChebTech, varargin...) = rdivide(c, f, varargin...)

# ----------------------------------------------------------------- mtimes ----
"""
    mtimes(f, c)

Port of @chebtech/mtimes.m: `f * c` for a chebtech `f` and a number or an
m x k matrix `c` (array-valued linear combination).  Two chebtech objects
cannot be multiplied with `*` (use `.*`).
"""
function mtimes(f::ChebTech, c::Union{Number,AbstractArray})
    if isempty(f) || (c isa Union{AbstractArray,ChebTech} && isempty(c))
        return typeof(f)()
    elseif c isa ChebTech
        cheb_error("CHEBFUN:CHEBTECH:mtimes:chebtechMtimesChebtech",
                   "Use .* to multiply CHEBTECH objects.")
    elseif c isa _NumOrArr && _isdouble(c)
        nr = c isa Number ? 1 : size(c, 1)
        if size(f.coeffs, 2) != nr && length(c) > 1
            cheb_error("CHEBFUN:CHEBTECH:mtimes:size2", "Inner matrix dimensions must agree.")
        end
        f = copy(f)
        f.coeffs = c isa Number ? f.coeffs .* c : f.coeffs * (c isa AbstractVector ? reshape(c, :, 1) : c)
        if all(vec(vscale(f)) .== 0)
            f.coeffs = zeros(1, size(f.coeffs, 2))
        end
        return f
    end
    cheb_error("CHEBFUN:CHEBTECH:mtimes:chebtechMtimesUnknown",
               "mtimes does not know how to multiply a CHEBTECH and a $(_classname(c)).")
end
function mtimes(c::Union{Number,AbstractArray}, f::ChebTech)
    if (c isa AbstractArray && isempty(c)) || isempty(f)
        return typeof(f)()
    end
    if length(c) > 1
        cheb_error("CHEBFUN:CHEBTECH:mtimes:size", "Inner matrix dimensions must agree.")
    end
    return mtimes(f, c)
end
mtimes(f::ChebTech, g::ChebTech) =
    (isempty(f) || isempty(g)) ? typeof(f)() :
    cheb_error("CHEBFUN:CHEBTECH:mtimes:chebtechMtimesChebtech", "Use .* to multiply CHEBTECH objects.")

*(f::ChebTech, c::Number) = mtimes(f, c)
*(c::Number, f::ChebTech) = mtimes(c, f)
*(f::ChebTech, c::AbstractArray) = mtimes(f, c)
*(c::AbstractArray, f::ChebTech) = mtimes(c, f)
*(f::ChebTech, g::ChebTech) = mtimes(f, g)

# --------------------------------------------------------------- mrdivide ----
"""
    mrdivide(A, B)

Port of @chebtech/mrdivide.m: `A / B` where one argument is a chebtech and
the other a number or matrix (least-squares via `qr` for matrices).
"""
mrdivide(A::ChebTech, B) = _chebtech_mrdivide(A, B)
mrdivide(A, B::ChebTech) = _chebtech_mrdivide(A, B)
mrdivide(A::ChebTech, B::ChebTech) = _chebtech_mrdivide(A, B)
function _chebtech_mrdivide(A, B)
    sizeB2 = B isa Number ? 1 : (B isa AbstractVector ? 1 : size(B, 2))
    sizeA2 = A isa Number ? 1 : (A isa AbstractVector ? 1 : size(A, 2))
    if sizeB2 != sizeA2 && !(_isdouble(B) && B isa Number)
        cheb_error("CHEBFUN:CHEBTECH:mrdivide:size", "Matrix dimensions must agree.")
    elseif A isa ChebTech && B isa _NumOrArr && _isdouble(B)
        if !_anynz(B)
            return make(typeof(A), fill(NaN, 1, size(A, 2)))
        elseif length(B) == 1
            X = copy(A)
            X.coeffs = A.coeffs ./ (B isa Number ? B : B[1])
            return X
        else
            Q, R = qr(A, 0; nargout = 2)
            return mtimes(Q, R / (B isa AbstractVector ? rowmat(B) : B))
        end
    elseif A isa _NumOrArr && _isdouble(A) && B isa ChebTech
        Q, R = qr(B, 0; nargout = 2)
        Am = A isa Number ? fill(A, 1, 1) : (A isa AbstractVector ? rowmat(A) : A)
        return mtimes(Q, transpose(Am / R))
    elseif A isa ChebTech && B isa ChebTech
        cheb_error("CHEBFUN:CHEBTECH:mrdivide:chebtechDivChebtech", "Use ./ to divide by a CHEBTECH.")
    end
    cheb_error("CHEBFUN:CHEBTECH:mrdivide:badArg",
               "$(_classname(A))/$(_classname(B)) is not well-defined.")
end
/(f::ChebTech, c::Number) = mrdivide(f, c)
/(c::Number, f::ChebTech) = mrdivide(c, f)
/(f::ChebTech, c::AbstractArray) = mrdivide(f, c)
/(c::AbstractArray, f::ChebTech) = mrdivide(c, f)
/(f::ChebTech, g::ChebTech) = mrdivide(f, g)

# --------------------------------------------------------------- mldivide ----
"""
    mldivide(A, B)

Port of @chebtech/mldivide.m: least-squares solution `X` of `A*X = B` for
chebtech objects `A` (array-valued) and `B` of the same class.
"""
mldivide(A::ChebTech, B) = _chebtech_mldivide(A, B)
mldivide(A, B::ChebTech) = _chebtech_mldivide(A, B)
mldivide(A::ChebTech, B::ChebTech) = _chebtech_mldivide(A, B)
function _chebtech_mldivide(A, B)
    if !(A isa ChebTech) || !(B isa ChebTech) || typeof(A) != typeof(B)
        cheb_error("CHEBFUN:CHEBTECH:mldivide:chebtechMldivideUnknown",
                   "Arguments to CHEBTECH mldivide must both be CHEBTECH objects" *
                   "of the same type.")
    end
    Q, R = qr(A, 0; nargout = 2)
    return R \ innerProduct(Q, B)
end
\(f::ChebTech, g::ChebTech) = mldivide(f, g)
\(f::ChebTech, g::_NumOrArr) = mldivide(f, g)
\(g::_NumOrArr, f::ChebTech) = mldivide(g, f)

# ------------------------------------------------------------------ power ----
"""
    power(f, b)

Port of @chebtech/power.m: `f .^ b` computed by `compose` (with
extrapolation for complex `f`).  Either argument may be a number.
"""
function power(f::ChebTech, b::ChebTech)
    pref = techPref(f)
    if !isreal(f)
        pref.extrapolate = true
    end
    return compose(f, mpower, b, nothing, pref)
end
function power(f::ChebTech, b::_NumOrArr)
    pref = techPref(f)
    if !isreal(f)
        pref.extrapolate = true
    end
    br = _asrow(b)
    return compose(f, VecOp(V -> mpower(V, br)), nothing, nothing, pref)
end
function power(f::_NumOrArr, b::ChebTech)
    pref = techPref(b)
    if !isreal(f)
        pref.extrapolate = true
    end
    fr = _asrow(f)
    return compose(b, VecOp(V -> mpower(fr, V)), nothing, nothing, pref)
end
