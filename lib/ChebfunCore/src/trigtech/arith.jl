# Arithmetic of @trigtech.
# (Ported from @trigtech/{plus,minus,uminus,uplus,times,mtimes,rdivide,
#  ldivide,mrdivide,mldivide,power,abs,sign,real,imag,conj,and,or,any}.m)

const _TTNum = Union{Number,AbstractArray}

"""MATLAB row-vector convention for numeric operands: a Julia Vector is
treated as a row; 1x1 arrays become scalars."""
_tt_operand(g::Number) = g
function _tt_operand(g::AbstractArray)
    length(g) == 1 && ndims(g) <= 2 && return g[1]
    g isa AbstractVector && return reshape(g, 1, :)
    return g
end

_tt_isemptyarg(g) = g === nothing || (g isa AbstractArray && isempty(g)) ||
                    (g isa TrigTech && isempty(g))

# ------------------------------------------------------------------ plus -----

"""
    plus(f::TrigTech, g)      (also f + g)

Port of @trigtech/plus.m: TRIGTECH + TRIGTECH or TRIGTECH + double (scalar or
1 x m row).
"""
function plus(f::TrigTech, g::TrigTech)
    (isempty(f) || isempty(g)) && return TrigTech()
    nf = size(f.values, 1)
    ng = size(g.values, 1)
    if nf > ng
        g = prolong(g, nf)
    elseif nf < ng
        f = prolong(f, ng)
    end
    f = copy(f)
    f.values = f.values .+ g.values
    f.coeffs = vals2coeffs(TrigTech, f.values)
    f.isReal = f.isReal .& g.isReal
    f.values = _tt_realcols(f.values, f.isReal)
    if !_tt_anynz(f.values) || !_tt_anynz(f.coeffs)
        ishappy = f.ishappy && g.ishappy
        z = zeros(1, size(f.values, 2))
        data = MStruct(vscale = z)
        f = make(TrigTech, z, data)
        f.ishappy = ishappy
    else
        f.ishappy = f.ishappy && g.ishappy
    end
    return f
end
function plus(f::TrigTech, g::_TTNum)
    (isempty(f) || isempty(g)) && return TrigTech()
    g = _tt_operand(g)
    f = copy(f)
    f.values = f.values .+ g
    coeffs = f.coeffs
    if size(g, 2) > 1 && size(coeffs, 2) == 1
        coeffs = repeat(coeffs, 1, size(g, 2))
    end
    N = size(coeffs, 1)
    const_index = isodd(N) ? (N + 1) ÷ 2 : N ÷ 2 + 1
    T = promote_type(eltype(coeffs), eltype(g))
    coeffs = Matrix{T}(coeffs)
    coeffs[const_index, :] = coeffs[const_index:const_index, :] .+ g
    f.coeffs = coeffs
    f.isReal = f.isReal .& isreal(g)
    return f
end
plus(g::_TTNum, f::TrigTech) = plus(f, g)
+(f::TrigTech, g::TrigTech) = plus(f, g)
+(f::TrigTech, g::_TTNum) = plus(f, g)
+(g::_TTNum, f::TrigTech) = plus(f, g)
"""Port of @trigtech/uplus.m."""
uplus(f::TrigTech) = f
+(f::TrigTech) = f

"""Port of @trigtech/uminus.m."""
function uminus(f::TrigTech)
    f = copy(f)
    f.values = -f.values
    f.coeffs = -f.coeffs
    return f
end
-(f::TrigTech) = uminus(f)

"""Port of @trigtech/minus.m: plus(f, uminus(g))."""
minus(f::TrigTech, g::TrigTech) = plus(f, uminus(g))
minus(f::TrigTech, g::_TTNum) = plus(f, -g)
minus(f::_TTNum, g::TrigTech) = plus(f, uminus(g))
-(f::TrigTech, g::TrigTech) = minus(f, g)
-(f::TrigTech, g::_TTNum) = minus(f, g)
-(f::_TTNum, g::TrigTech) = minus(f, g)

# ----------------------------------------------------------------- times -----

"""
    times(f, g)       (also f .* g)

Port of @trigtech/times.m: pointwise product of TRIGTECH objects, or of a
TRIGTECH and a double (scalar or 1 x m row).
"""
function times(f::TrigTech, g::_TTNum, args...)
    (isempty(f) || isempty(g)) && return TrigTech()
    g = _tt_operand(g)
    f = copy(f)
    if size(g, 2) > 1
        f.values = f.values .* g
        f.coeffs = vals2coeffs(TrigTech, f.values)
    else
        f.values = f.values * g
        f.coeffs = f.coeffs * g
    end
    f.isReal = f.isReal .& isreal(g)
    return f
end
times(g::_TTNum, f::TrigTech, args...) = times(f, g, args...)
function times(f::TrigTech, g::TrigTech, args...)
    (isempty(f) || isempty(g)) && return TrigTech()
    if size(f.values, 1) == 1
        return times(g, f.values)
    elseif size(g.values, 1) == 1
        return times(f, g.values)
    end
    fn, fm = size(f.values)
    gn, gm = size(g.values)
    fNew = prolong(f, fn + gn - 1)
    if fm != gm
        if fm == 1
            fNew = copy(fNew)
            fNew.values = repeat(fNew.values, 1, gm)
            fNew.coeffs = repeat(fNew.coeffs, 1, gm)
        elseif gm == 1
            g = copy(g)
            g.values = repeat(g.values, 1, fm)
            g.coeffs = repeat(g.coeffs, 1, fm)
        else
            cheb_error("CHEBFUN:TRIGTECH:times:dim2", "Inner matrix dimensions must agree.")
        end
    end
    pos = false
    if isequal(f, g)
        values = fNew.values .^ 2
        if isreal(f)
            pos = true
        end
    elseif isequal(conj(f), g)
        values = conj.(fNew.values) .* fNew.values
        pos = true
    else
        gNew = prolong(g, fn + gn - 1)
        values = fNew.values .* gNew.values
    end
    f = copy(f)
    f.values = values
    f.coeffs = vals2coeffs(TrigTech, values)
    f.ishappy = f.ishappy && g.ishappy
    f = simplify(f)
    f = copy(f)
    if pos
        f.values = abs.(f.values)
        f.coeffs = vals2coeffs(TrigTech, f.values)
        f.isReal = trues(size(f.coeffs, 2))
    else
        f.isReal = f.isReal .& g.isReal
    end
    f.values = _tt_realcols(f.values, f.isReal)
    return f
end

"""
    mtimes(f, c)      (also f * c, c * f)

Port of @trigtech/mtimes.m: TRIGTECH times a scalar or a matrix (linear
combination of columns).
"""
function mtimes(f::TrigTech, c)
    (isempty(f) || _tt_isemptyarg(c)) && return TrigTech()
    if c isa TrigTech
        cheb_error("CHEBFUN:TRIGTECH:mtimes:trigtechMtimesTrigtech",
                   "Use .* to multiply TRIGTECH objects.")
    elseif _tt_isdouble(c)
        if c isa AbstractArray && size(f.values, 2) != size(c, 1) && length(c) > 1
            cheb_error("CHEBFUN:TRIGTECH:mtimes:size2", "Inner matrix dimensions must agree.")
        end
        f = copy(f)
        if c isa Number || length(c) == 1
            cs = c isa Number ? c : c[1]
            f.values = f.values * cs
            f.coeffs = f.coeffs * cs
            nc = c isa Number ? 1 : size(c, 2)
        else
            f.values = f.values * c
            f.coeffs = f.coeffs * c
            nc = size(c, 2)
        end
        f.isReal = fill(all(f.isReal) & isreal(c), nc)
        if all(vscale(f) .== 0)
            f.values = zeros(1, size(f.values, 2))
            f.coeffs = zeros(1, size(f.values, 2))
        end
        return f
    end
    cheb_error("CHEBFUN:TRIGTECH:mtimes:trigtechMtimesUnknown",
               "mtimes does not know how to multiply a TRIGTECH and a $(_tt_mclass(c)).")
end
function mtimes(c::_TTNum, f::TrigTech)
    (_tt_isemptyarg(c) || isempty(f)) && return TrigTech()
    if c isa AbstractArray && length(c) > 1
        cheb_error("CHEBFUN:TRIGTECH:mtimes:size", "Inner matrix dimensions must agree.")
    end
    return mtimes(f, c)
end
*(f::TrigTech, c::TrigTech) = mtimes(f, c)
*(f::TrigTech, c::Union{Number,AbstractArray}) = mtimes(f, c)
*(c::Union{Number,AbstractArray}, f::TrigTech) = mtimes(c, f)

# --------------------------------------------------------------- rdivide -----

"""
    rdivide(f, c, pref=nothing)     (also f ./ c)

Port of @trigtech/rdivide.m.
"""
function rdivide(f::TrigTech, c::_TTNum, pref = nothing)
    if !_tt_isdouble(c)
        cheb_error("CHEBFUN:TRIGTECH:rdivide:trigtechRdivideUnknown",
                   "rdivide does not know how to divide a TRIGTECH and a $(_tt_mclass(c)).")
    end
    if c isa AbstractVector
        c = reshape(c, 1, :)
    end
    if size(c, 1) > 1 || (length(c) > 1 && size(f.values, 2) != size(c, 2))
        cheb_error("CHEBFUN:TRIGTECH:rdivide:size", "Matrix dimensions must agree.")
    end
    if !any(x -> x != 0, c)
        f = make(TrigTech, fill(NaN, 1, size(f, 2)))
    elseif length(c) == 1
        cs = c isa Number ? c : c[1]
        f = copy(f)
        f.values = f.values / cs
        f.coeffs = f.coeffs / cs
    else
        f = copy(f)
        n = size(f.values, 1)
        V = f.values ./ repeat(c, n, 1)
        C = f.coeffs ./ repeat(c, n, 1)
        z = vec(c .== 0)
        V = Matrix{promote_type(eltype(V), Float64)}(V)
        C = Matrix{promote_type(eltype(C), Float64)}(C)
        V[:, z] .= NaN
        C[:, z] .= NaN
        f.values = V
        f.coeffs = C
    end
    f.isReal = f.isReal .& isreal(c)
    return f
end
function rdivide(f::TrigTech, c::TrigTech, pref = nothing)
    pref = pref === nothing ? techPref(TrigTech) : pref
    return compose(f, /, c, pref)
end
function rdivide(f::_TTNum, c::TrigTech, pref = nothing)
    pref = pref === nothing ? techPref(TrigTech) : pref
    op = VecOp(x -> f ./ x)
    return compose(c, op, nothing, pref)
end

"""Port of @trigtech/ldivide.m: rdivide(c, f)."""
ldivide(f::TrigTech, c, args...) = rdivide(c, f, args...)
ldivide(f::_TTNum, c::TrigTech, args...) = rdivide(c, f, args...)

# -------------------------------------------------------------- mrdivide -----

"""
    mrdivide(A, B)     (also A / B)

Port of @trigtech/mrdivide.m: TRIGTECH / double (scalar or least squares
via QR) and double / TRIGTECH.
"""
mrdivide(A::TrigTech, B) = _tt_mrdivide(A, B)
mrdivide(A::_TTNum, B::TrigTech) = _tt_mrdivide(A, B)
function _tt_mrdivide(A, B)
    sA = size(A, 2)
    sB = size(B, 2)
    Bscalar = B isa Number || (B isa AbstractArray && length(B) == 1)
    if sB != sA && !(_tt_isdouble(B) && Bscalar)
        cheb_error("CHEBFUN:TRIGTECH:mrdivide:size", "Matrix dimensions must agree.")
    elseif A isa TrigTech && _tt_isdouble(B)
        if !any(x -> x != 0, B)
            return make(TrigTech, fill(NaN, 1, size(A, 2)))
        elseif Bscalar
            b = B isa Number ? B : B[1]
            X = copy(A)
            X.values = A.values / b
            X.coeffs = A.coeffs / b
            X.isReal = A.isReal .& isreal(b)
            return X
        else
            Q, R = qr(A, 0; nargout = 2)
            return mtimes(Q, R / B)
        end
    elseif B isa TrigTech && _tt_isdouble(A)
        Q, R = qr(B, 0; nargout = 2)
        Am = A isa Number ? fill(A, 1, 1) : (A isa AbstractVector ? reshape(A, 1, :) : A)
        return mtimes(Q, transpose(Am / R))
    elseif A isa TrigTech && B isa TrigTech
        cheb_error("CHEBFUN:TRIGTECH:mrdivide:trigtechDivTrigtech", "Use ./ to divide by a TRIGTECH.")
    end
    cheb_error("CHEBFUN:TRIGTECH:mrdivide:badArg",
               "$(_tt_mclass(A))/$(_tt_mclass(B)) is not well-defined.")
end
/(f::TrigTech, B::TrigTech) = mrdivide(f, B)
/(f::TrigTech, B::Union{Number,AbstractArray}) = mrdivide(f, B)
/(A::Union{Number,AbstractArray}, f::TrigTech) = mrdivide(A, f)

"""
    mldivide(A, B)     (also A \\ B)

Port of @trigtech/mldivide.m: least-squares solution X of A*X = B for
TRIGTECH objects A and B (via QR).
"""
mldivide(A::TrigTech, B) = _tt_mldivide(A, B)
mldivide(A::_TTNum, B::TrigTech) = _tt_mldivide(A, B)
function _tt_mldivide(A, B)
    if !(A isa TrigTech) || !(B isa TrigTech)
        cheb_error("CHEBFUN:TRIGTECH:mldivide:trigtechMldivideUnknown",
                   "Arguments to TRIGTECH mldivide must both be TRIGTECH objectsof the same type.")
    end
    Q, R = qr(A, 0; nargout = 2)
    return R \ innerProduct(Q, B)
end
\(A::TrigTech, B::TrigTech) = mldivide(A, B)
\(A::TrigTech, B::Union{Number,AbstractArray}) = mldivide(A, B)
\(A::Union{Number,AbstractArray}, B::TrigTech) = mldivide(A, B)

# ----------------------------------------------------------------- power -----

"""
    power(f, b)     (also f .^ b)

Port of @trigtech/power.m (via compose).
"""
function power(f::TrigTech, b::TrigTech)
    pref = techPref(TrigTech)
    return compose(f, VecOp((x, y) -> mpower(x, y)), b, pref)
end
function power(f::TrigTech, b::_TTNum)
    pref = techPref(TrigTech)
    return compose(f, VecOp(x -> mpower(x, b)), nothing, pref)
end
function power(f::_TTNum, b::TrigTech)
    pref = techPref(TrigTech)
    return compose(b, VecOp(x -> mpower(f, x)), nothing, pref)
end

# ---------------------------------------------------- unary functions --------

"""Port of @trigtech/abs.m."""
function Base.abs(f::TrigTech, args...)
    if isreal(f) || isreal(mtimes(im, f))
        f = copy(f)
        f.values = abs.(f.values)
        f.coeffs = vals2coeffs(TrigTech, f.values)
        f.isReal = trues(size(f.coeffs, 2))
        return f
    end
    return compose(f, abs, nothing, args...)
end

"""Port of @trigtech/sign.m."""
function Base.sign(f::TrigTech, pref = nothing)
    if isreal(f)
        arbitraryPoint = 0.1273881594
        fx = _tt_fevalmat(f, [-1.0, arbitraryPoint, 1.0])
        meanfx = sum(fx; dims = 1) ./ size(fx, 1)
        f = copy(f)
        f.coeffs = sign.(meanfx)
        f.values = f.coeffs
        return f
    end
    return compose(f, VecOp(x -> x ./ abs.(x)))
end

"""Port of @trigtech/real.m."""
function Base.real(f::TrigTech)
    isreal(f) && return f
    f = copy(f)
    f.values = real.(f.values)
    if !_tt_anynz(f.values)
        f = make(TrigTech, zeros(1, size(f.values, 2)))
        f.ishappy = true
    else
        f.coeffs = vals2coeffs(TrigTech, f.values)
    end
    f.isReal = trues(size(f, 2))
    return simplify(f)
end

"""Port of @trigtech/imag.m."""
function Base.imag(f::TrigTech)
    if isreal(f)
        f = make(TrigTech, zeros(1, size(f.values, 2)))
        f.ishappy = true
    else
        f = copy(f)
        f.values = imag.(f.values)
        f.coeffs = vals2coeffs(TrigTech, f.values)
        f.isReal = trues(size(f.values, 2))
    end
    return f
end

"""Port of @trigtech/conj.m."""
function Base.conj(f::TrigTech)
    id = .!f.isReal
    all(.!id) && return f
    f = copy(f)
    idx = [j for j in findall(id) if j <= size(f.values, 2)]
    V = Matrix{ComplexF64}(f.values)
    C = Matrix{ComplexF64}(f.coeffs)
    V[:, idx] = conj.(V[:, idx])
    C[:, idx] = reverse(conj.(C[:, idx]); dims = 1)
    f.values = V
    f.coeffs = C
    return f
end

"""Port of @trigtech/and.m."""
function and(f::TrigTech, g::TrigTech)
    arbitraryPoint = 0.1273881594
    f = copy(f)
    f.coeffs = (rowmat(feval(f, arbitraryPoint)) .!= 0) .& (rowmat(feval(g, arbitraryPoint)) .!= 0)
    f.isReal = trues(size(f.coeffs, 2))
    return f
end
Base.:&(f::TrigTech, g::TrigTech) = and(f, g)

"""Port of @trigtech/or.m."""
function or(f::TrigTech, g::TrigTech)
    arbitraryPoint = 0.1273881594
    f = copy(f)
    f.coeffs = (rowmat(feval(f, arbitraryPoint)) .!= 0) .| (rowmat(feval(g, arbitraryPoint)) .!= 0)
    f.isReal = trues(size(f.coeffs, 2))
    return f
end
Base.:|(f::TrigTech, g::TrigTech) = or(f, g)

"""
    any(f::TrigTech, dim=1)

Port of @trigtech/any.m: `dim = 1` gives a 1 x m logical row (any nonzero
value in each column); `dim = 2` gives a TRIGTECH.
"""
function Base.any(f::TrigTech, dim::Integer = 1)
    if dim == 1
        V = f.values
        isempty(V) && return false
        size(V, 1) == 1 && return _tt_anynz(V)
        return reshape([_tt_anynz(view(V, :, j)) for j in axes(V, 2)], 1, :)
    elseif dim == 2
        a = copy(f)
        arbitraryPoint = 0.1273881594
        a.values = _tt_anynz(feval(a, arbitraryPoint))
        a.coeffs = a.values
        a.isReal = trues(size(f.coeffs, 2))
        return a
    end
    cheb_error("TRIGTECH:any:dim", "DIM input must be 1 or 2.")
end
