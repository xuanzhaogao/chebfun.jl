# Ports of the coefficient/value conversion wrappers:
# chebcoeffs2chebvals.m, chebcoeffs2legcoeffs.m, chebcoeffs2legvals.m,
# chebvals2chebcoeffs.m, chebvals2chebvals.m, chebvals2legcoeffs.m,
# chebvals2legvals.m, legcoeffs2chebcoeffs.m, legcoeffs2chebvals.m,
# legcoeffs2legvals.m, legvals2chebcoeffs.m, legvals2chebvals.m,
# legvals2legcoeffs.m, chebpolyval.m, chebpolyvalm.m.
#
# Vector input gives Vector output; matrix input acts on columns.

"""
    chebvals = chebcoeffs2chebvals(chebcoeffs, kind=2)

Port of chebcoeffs2chebvals.m: values at Chebyshev points of the given kind.
"""
function chebcoeffs2chebvals(chebcoeffs, kind = 2)
    if kind == 1
        out = coeffs2vals(ChebTech1, _tomat(chebcoeffs))
    elseif kind == 2
        out = coeffs2vals(ChebTech2, _tomat(chebcoeffs))
    else
        cheb_error("CHEBFUN:chebcoeffs2chebvals:kind", "Invalid Chebyshev kind. Must be 1 or 2.")
    end
    return _fromat(out, chebcoeffs)
end

"""Port of chebcoeffs2legcoeffs.m (= cheb2leg)."""
chebcoeffs2legcoeffs(chebcoeffs) = cheb2leg(chebcoeffs)

"""Port of chebcoeffs2legvals.m: values at Legendre points (via chebfun_ndct)."""
chebcoeffs2legvals(c_cheb) = chebfun_ndct(c_cheb)

"""
    chebcoeffs = chebvals2chebcoeffs(chebvals, kind=2)

Port of chebvals2chebcoeffs.m.
"""
function chebvals2chebcoeffs(chebvals, kind = 2)
    if kind == 1
        out = vals2coeffs(ChebTech1, _tomat(chebvals))
    elseif kind == 2
        out = vals2coeffs(ChebTech2, _tomat(chebvals))
    else
        cheb_error("CHEBFUN:chebvals2chebcoeffs:kind", "Invalid Chebyshev kind. Must be 1 or 2.")
    end
    return _fromat(out, chebvals)
end

"""
    vout = chebvals2chebvals(vin, kind1, kind2)

Port of chebvals2chebvals.m: convert values at Chebyshev points of kind
`kind1` to values at Chebyshev points of kind `kind2`.
"""
function chebvals2chebvals(vin, kind1, kind2)
    if kind1 == kind2
        return vin
    elseif kind1 == 1 && kind2 == 2
        c = vals2coeffs(ChebTech1, _tomat(vin))
        vout = coeffs2vals(ChebTech2, c)
    elseif kind1 == 2 && kind2 == 1
        c = vals2coeffs(ChebTech2, _tomat(vin))
        vout = coeffs2vals(ChebTech1, c)
    else
        cheb_error("CHEBFUN:chebvals2chebcoeffs:kind", "Invalid chebkind.")
    end
    return _fromat(vout, vin)
end

# Split varargin into the (last) numeric argument and the (last) char argument.
function _split_numeric_char(args)
    v1 = Any[]
    v2 = Any[]
    for a in args
        if a isa Number || a isa AbstractArray{<:Number}
            v1 = Any[a]
        elseif a isa AbstractString || a isa Symbol
            v2 = Any[a]
        end
    end
    return v1, v2
end

"""
    c_leg = chebvals2legcoeffs(v_cheb, kind=2, normalize...)

Port of chebvals2legcoeffs.m: numeric extra arguments give the Chebyshev
kind, string arguments are passed to `cheb2leg` (e.g. "norm").
"""
function chebvals2legcoeffs(v_cheb, varargin...)
    v1, v2 = _split_numeric_char(varargin)
    c_cheb = chebvals2chebcoeffs(v_cheb, v1...)   # Convert to Chebyshev coefficients.
    return cheb2leg(c_cheb, v2...)                 # Convert to Legendre coefficients.
end

"""
    legvals = chebvals2legvals(chebvals, kind=2)

Port of chebvals2legvals.m.
"""
function chebvals2legvals(chebvals, kind = 2)
    if kind == 1
        chebcoeffs = vals2coeffs(ChebTech1, _tomat(chebvals))
    elseif kind == 2
        chebcoeffs = vals2coeffs(ChebTech2, _tomat(chebvals))
    else
        cheb_error("CHEBFUN:chebvals2legvals:kind", "Invalid Chebyshev kind. Must be 1 or 2.")
    end
    return _fromat(chebfun_ndct(chebcoeffs), chebvals)
end

"""Port of legcoeffs2chebcoeffs.m (= leg2cheb)."""
legcoeffs2chebcoeffs(legcoeffs) = leg2cheb(legcoeffs)

"""
    v_cheb = legcoeffs2chebvals(c_leg, kind=2, normalize...)

Port of legcoeffs2chebvals.m: numeric extra arguments give the Chebyshev
kind, string arguments are passed to `leg2cheb`.
"""
function legcoeffs2chebvals(c_leg, varargin...)
    v1, v2 = _split_numeric_char(varargin)
    c_cheb = leg2cheb(c_leg, v2...)               # Convert to Chebyshev coefficients.
    return chebcoeffs2chebvals(c_cheb, v1...)     # Convert to Chebyshev values.
end

"""Port of legcoeffs2legvals.m (= chebfun_dlt)."""
legcoeffs2legvals(legcoeffs) = chebfun_dlt(legcoeffs)

"""Port of legvals2chebcoeffs.m."""
function legvals2chebcoeffs(v_leg)
    c_leg = chebfun_idlt(v_leg)      # Convert to Legendre coefficients.
    return leg2cheb(c_leg)           # Convert to Chebyshev coefficients.
end

"""Port of legvals2chebvals.m."""
function legvals2chebvals(legvals, varargin...)
    legcoeffs = chebfun_idlt(legvals)
    return legcoeffs2chebvals(legcoeffs, varargin...)
end

"""Port of legvals2legcoeffs.m (= chebfun_idlt)."""
legvals2legcoeffs(legvals) = chebfun_idlt(legvals)

"""
    y = chebpolyval(p, x)

Port of chebpolyval.m: evaluate the Chebyshev series with coefficients `p`
given in *descending* order (`p[end]` is the T_0 coefficient; columns of a
matrix `p` are separate series) at the numeric points `x`.
For a scalar-valued ChebFun `x`, the result is evaluated in ChebFun arithmetic.
"""
function chebpolyval(p, x)
    if !(p isa Number || p isa AbstractArray{<:Number})
        cheb_error("CHEBFUN:chebpolyval:firstArg",
                   "First input argument must be a vector or a matrix.")
    end
    pm = p isa Number ? fill(p, 1, 1) : _tomat(p)
    pm = pm[end:-1:1, :]
    if x isa Number || x isa AbstractArray{<:Number}
        f = chebtech2(ValsCoeffs(nothing, pm))
        return feval(f, x)
    end
    cheb_error("CHEBFUN:chebpolyval:notImplemented",
               "CHEBPOLYVAL with a non-numeric X is not supported.")
end

"""
    P = chebpolyvalm(p, A)

Port of chebpolyvalm.m: evaluate the Chebyshev series with coefficients `p`
(descending order) at the square matrix `A` (Clenshaw's algorithm).
"""
function chebpolyvalm(p, A::AbstractMatrix)
    n, m = size(A)
    if n != m
        cheb_error("CHEBFUN:chebpolyvalm:square", "Matrix must be square")
    end
    if p isa AbstractMatrix && min(size(p)...) > 1
        cheb_error("CHEBFUN:chebpolyvalm:vector", "P must be a vector.")
    end
    pv = reverse(vec(collect(p)))
    pv = Vector{promote_type(eltype(pv), Float64)}(pv)
    pv[1] = 2 * pv[1]
    n = length(pv)
    T = promote_type(eltype(pv), eltype(A), Float64)
    BOld = zeros(T, m, m)
    B = zeros(T, m, m)
    BNew = B
    Im = Matrix{T}(I, m, m)
    for k in n:-1:1
        BOld = B
        B = BNew
        BNew = pv[k] .* Im .+ 2 .* A * B .- BOld
    end
    return 0.5 .* (BNew .- BOld)
end
