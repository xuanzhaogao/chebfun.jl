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
function plus(f::ChebTech, g::ChebTech)
    (isempty(f) || isempty(g)) && return typeof(f)()
    nf = size(f.coeffs, 1)
    ng = size(g.coeffs, 1)
    if nf > ng
        g = prolong(g, nf)
    elseif nf < ng
        f = prolong(f, ng)
    end
    f = copy(f)
    tol = eps() .* mmax(vscale(f), vscale(g))
    f.coeffs = f.coeffs .+ g.coeffs
    absCoeffs = abs.(f.coeffs)
    isz = absCoeffs .< 0.2 .* tol
    if all(isz)
        # Result is identically zero.
        ishappy = f.ishappy && g.ishappy
        z = zeros(1, size(f.coeffs, 2))
        data = MStruct(vscale = z)
        f = make(typeof(f), z, data)
        f.ishappy = ishappy
    else
        f.ishappy = f.ishappy && g.ishappy
    end
    return f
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
    c = Matrix{T}(c)
    c[1, :] = c[1:1, :] .+ g
    f.coeffs = c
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
minus(f::ChebTech, g::ChebTech) = plus(f, uminus(g))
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
    if size(g, 2) > 1
        f.coeffs = f.coeffs .* g
    else
        f.coeffs = f.coeffs .* (g isa Number ? g : g[1])
    end
    if !_anynz(f.coeffs)
        f.coeffs = 0 .* f.coeffs[1:1, :]
    end
    return f
end
times(g::_NumOrArr, f::ChebTech, varargin...) = times(f, g, varargin...)
function times(f::ChebTech, g::ChebTech, varargin...)
    (isempty(f) || isempty(g)) && return typeof(f)()
    if size(f.coeffs, 1) == 1
        # If F is constant, just multiply the coeffs of G by F:
        return times(g, f.coeffs)
    elseif size(g.coeffs, 1) == 1
        # If G is constant, just multiply the coeffs of F by G:
        return times(f, g.coeffs)
    end
    f = copy(f)
    coeffs, pos = _coeff_times_main(f.coeffs, g.coeffs)
    f.coeffs = coeffs
    f.ishappy = f.ishappy && g.ishappy
    f = simplify(f)
    if pos
        # Here we know that the product of F and G should be positive. However,
        # SIMPLIFY may have destroyed this property, so we enforce it.
        values = abs.(coeffs2vals(typeof(f), f.coeffs))
        f = copy(f)
        f.coeffs = vals2coeffs(typeof(f), values)
    end
    return f
end

function _coeff_times_main(f::AbstractMatrix, g::AbstractMatrix)
    fn, fm = size(f)
    gn, gm = size(g)
    N = fn + gn - 1
    T = promote_type(eltype(f), eltype(g))
    F = zeros(eltype(f), N, fm); F[1:fn, :] = f
    G = zeros(eltype(g), N, gm); G[1:gn, :] = g
    if fm != gm
        if fm == 1
            F = repeat(F, 1, gm)
        elseif gm == 1
            G = repeat(G, 1, fm)
        else
            cheb_error("CHEBFUN:CHEBTECH:times:dim2", "Inner matrix dimensions must agree.")
        end
    end
    pos = false
    if mtrue(mall(F .== G))
        coeffs = _coeff_times(F, G)
        if isreal(F)
            pos = true
        end
    elseif mtrue(mall(conj.(F) .== G))
        coeffs = _coeff_times(conj.(F), G)
        pos = true
    else
        coeffs = _coeff_times(F, G)
    end
    return coeffs, pos
end

# Multiplication of Chebyshev series in coefficient space via the FFT.
function _coeff_times(fc::AbstractMatrix, gc::AbstractMatrix)
    mn = size(fc, 1)
    t = [2 .* fc[1:1, :]; fc[2:end, :]]                    # Toeplitz vector.
    x = [2 .* gc[1:1, :]; gc[2:end, :]]                    # Embed in Circulant.
    xprime = _fftcols([x; x[end:-1:2, :]])        # FFT for Circulant mult.
    aprime = _fftcols([t; t[end:-1:2, :]])
    Tfg = _mifftcols(aprime .* xprime)                         # Diag in function space.
    hc = 0.25 .* [Tfg[1:1, :]; Tfg[2:end, :] .+ Tfg[end:-1:2, :]]  # Extract out result.
    return hc[1:mn, :]                                     # Take the first half.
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
    if length(c) == 1
        f.coeffs = f.coeffs ./ (c isa Number ? c : c[1])
    else
        crow = rowmat(c)
        cc = f.coeffs ./ crow
        cc[:, vec(crow .== 0)] .= NaN
        f.coeffs = cc
    end
    return f
end
function rdivide(f::ChebTech, c::ChebTech, pref = nothing)
    pref = pref === nothing ? techPref(f) : pref
    return compose(f, /, c, nothing, pref)
end
function rdivide(f::_NumOrArr, c::ChebTech, pref = nothing)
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
# Julia 1.13 lowers `f .^ 2` to broadcasted(literal_pow, Ref(^), f, Ref(Val(2))),
# which the generic method in src/compat/broadcast.jl does not match.
chebbroadcast(::typeof(Base.literal_pow), ::Base.RefValue{typeof(^)}, f::ChebTech,
              ::Base.RefValue{Val{p}}) where {p} = power(f, p)

function power(f::_NumOrArr, b::ChebTech)
    pref = techPref(b)
    if !isreal(f)
        pref.extrapolate = true
    end
    fr = _asrow(f)
    return compose(b, VecOp(V -> mpower(fr, V)), nothing, nothing, pref)
end
