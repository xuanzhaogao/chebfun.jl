# Port of @diskfunv: the DISKFUNV constructor and its methods.

# Broadcasting (MATLAB elementwise operators) on DISKFUNV objects is eager,
# see src/compat/broadcast.jl.
chebbroadcastable(::Type{DiskFunv}) = true
Base.BroadcastStyle(::Type{DiskFunv}) = ChebStyle()
Base.broadcastable(f::DiskFunv) = f

# Numeric arguments (MATLAB doubles).
const _DfvNum = Union{Number,AbstractArray{<:Number}}
# Arguments of the Julia operators with a DISKFUNV.
const _DfvArg = Union{Number,AbstractArray{<:Number},DiskFun,DiskFunv}

_diskfunv_isempty(x) = x === nothing || (x isa AbstractArray && isempty(x)) ||
    (x isa Union{SeparableApprox,DiskFunv} && isempty(x))

# A copy of F with the components replaced (value semantics).
function _diskfunv_setcomponents(F::DiskFunv, comps)
    F = copy(F)
    F.components = collect(Any, comps)
    return F
end

# ------------------------------------------------------------- constructor ---
"""
    diskfunv(f, g)
    diskfunv(f, g, "polar")
    diskfunv(f, g, "vectorize")

DISKFUNV constructor (port of @diskfunv/diskfunv.m): a vector-valued
function with two components defined on the unit disk.  The components may
be functions of (x, y) (or of (theta, r) with the "polar" flag), DISKFUN
objects, or numbers/matrices of values.  Each component is represented as a
DISKFUN.  `diskfunv()` is the empty DISKFUNV.

For more information see: A. Townsend, G. Wright, H. Wilber, "Computing
with functions in polar and spherical geometries, II. The disk", SISC 2017.
"""
function diskfunv(@nospecialize(varargin...))
    # Return an empty DISKFUNV:
    if isempty(varargin)
        return DiskFunv()
    end

    # This function calls the DISKFUN constructor once for each non-zero
    # component because a DISKFUNV is a vector of DISKFUN objects.

    # If the argument is a DISKFUNV, nothing to do:
    if varargin[1] isa DiskFunv
        return varargin[1]
    end

    # The domain will always be the following: (in polar coords)
    dom = [-pi, pi, 0.0, 1.0]

    varargin = Any[varargin...]

    # Go find the vectorize flag in the user inputs (if there):
    vectorize = false
    for jj in eachindex(varargin)
        if _sa_streq(varargin[jj], "vectorize")
            vectorize = true
            deleteat!(varargin, jj)
            break
        end
    end

    # if a function handle is supplied, check for 'polar' flag
    coordset = "cart"
    if varargin[1] isa Function || (length(varargin) >= 2 && varargin[2] isa Function)
        for jj in eachindex(varargin)
            if _sa_streq(varargin[jj], "polar")
                coordset = "polar"
                deleteat!(varargin, jj)
                break
            end
        end
    end

    # Unwrap input arguments; first two inputs are components
    fh = Any[]
    for jj in eachindex(varargin)
        v = varargin[jj]
        if (v isa AbstractVector || v isa Tuple) && !(v isa AbstractArray{<:Number})
            # (A MATLAB cell array of components.)
            for kk in eachindex(v)
                push!(fh, v[kk])
            end
        else
            push!(fh, v)
        end
    end
    varargin = fh

    # DISKFUNV objects are vector-valued so complain if there is only one
    # component:
    if length(fh) < 2
        cheb_error("CHEBFUN:DISKFUNV:diskfunv:arrayValued",
                   "Less than two components is not supported.")
    end

    # DISKFUNV objects cannot contain more than two components.
    # Complain if we have been given three or more.
    if length(fh) > 2
        cheb_error("CHEBFUN:DISKFUNV:diskfunv:arrayValued",
                   "More than two components is not supported.")
    end

    # Now, convert all function handles for the DISKFUNV components to
    # DISKFUN objects:
    for jj in 1:2
        v = varargin[jj]
        if v isa Function
            # Function handle:
            if !vectorize
                fh[jj] = diskfun(v, coordset)
            else
                fh[jj] = diskfun(v, "vectorize", coordset)
            end
        elseif v isa DiskFun
            # DISKFUN object:
            fh[jj] = v
        elseif v isa ChebFun || v isa _DfvNum
            # CHEBFUN or DOUBLE object:
            fh[jj] = diskfun(v)
        end
    end

    # Finally, assign the two components to make a DISKFUNV object:
    return DiskFunv(fh, false, dom, length(fh))
end

"""
    F = diskfunv_coeffs2diskfunv(X, Y)

Convert two matrices of Chebyshev-Fourier coefficients to a DISKFUNV (port
of the static method diskfunv.coeffs2diskfunv).
"""
function diskfunv_coeffs2diskfunv(X, Y)
    U = diskfun_coeffs2diskfun(X)
    V = diskfun_coeffs2diskfun(Y)
    return diskfunv(U, V)
end

"""
    X, Y = coeffs2(F::DiskFunv)
    X, Y = coeffs2(F::DiskFunv, m, n)

Fourier-Chebyshev coefficients of the components of a DISKFUNV (port of
@diskfunv/coeffs2.m).  Returns `()` for an empty DISKFUNV.
"""
function coeffs2(f::DiskFunv, varargin...)
    if isempty(f)
        return ()
    end
    F1 = f.components[1]
    F2 = f.components[2]
    if isempty(varargin)
        return coeffs2(F1), coeffs2(F2)
    else
        return coeffs2(F1, varargin...), coeffs2(F2, varargin...)
    end
end

"""
    X, Y = diskfunv_coeffs2vals(U, V)

Convert two matrices of Chebyshev-Fourier coefficients to values (port of
the static method diskfunv.coeffs2vals).
"""
diskfunv_coeffs2vals(U, V) = (diskfun_coeffs2vals(U), diskfun_coeffs2vals(V))

"""
    X, Y = diskfunv_vals2coeffs(U, V)

Convert two matrices of values to Chebyshev-Fourier coefficients (port of
the static method diskfunv.vals2coeffs).
"""
diskfunv_vals2coeffs(U, V) = (diskfun_vals2coeffs(U), diskfun_vals2coeffs(V))

# ----------------------------------------------------------------- compose ---
"""
    compose(F::DiskFunv, op)

Composition of a DISKFUNV with a CHEBFUN2 (the result is the DISKFUN
op(F1, F2)) or a CHEBFUN2V with two components (the result is a DISKFUNV)
(port of @diskfunv/compose.m).
"""
function compose(f::DiskFunv, op)
    if isempty(f) || _diskfunv_isempty(op)
        if op isa ChebFun2v
            return diskfunv()
        else
            return diskfun()
        end
    end

    if op isa ChebFun2
        f1 = f.components[1]
        f2 = f.components[2]

        rangef = minandmax2est(f)              # Estimate of image(f).
        tol = 100 * chebfun2eps() * max(vscale(f), vscale(op)) *
              norm(f1.domain, Inf)             # Tolerance.
        if !isSubset(rangef, op.domain, tol)
            cheb_error("CHEBFUN:DISKFUNV:COMPOSE:DomainMismatch2",
                       "OP(F) is not defined, since image(F) is not contained in domain(OP).")
        end

        return diskfun(VecOp((x, y) -> feval(op, feval(f1, x, y), feval(f2, x, y))))

    elseif op isa ChebFun2v
        if op.nComponents != 2
            cheb_error("CHEBFUN:DISKFUNV:compose:nComponents",
                       "CHEBFUN2V(DISKFUNV) is defined for CHEBFUN2V objects with 2 components.")
        end

        op1 = op.components[1]
        op2 = op.components[2]

        f1 = f.components[1]
        f2 = f.components[2]

        rangef = minandmax2est(f)              # Estimate of image(f).
        tol = 100 * chebfun2eps() * max(vscale(f), vscale(op)) *
              norm(f1.domain, Inf)             # Tolerance.
        if !isSubset(rangef, op1.domain, tol)
            cheb_error("CHEBFUN:DISKFUNV:COMPOSE:DomainMismatch2v",
                       "OP(F) is not defined, since image(F) is not contained in domain(OP).")
        end

        return diskfunv(VecOp((x, y) -> feval(op1, feval(f1, x, y), feval(f2, x, y))),
                        VecOp((x, y) -> feval(op2, feval(f1, x, y), feval(f2, x, y))))
    else
        cheb_error("CHEBFUN:DISKFUNV:COMPOSE:OP",
                   "Can compose a DISKFUNV with a CHEBFUN2 or CHEBFUN2V.")
    end
end

# ------------------------------------------------ conj, real, imag, uminus ---
for (fn, mfile) in ((:conj, "conj"), (:real, "real"), (:imag, "imag"))
    @eval begin
        """
            $($(string(fn)))(F::DiskFunv)

        Port of @diskfunv/$($mfile).m: applied to each component.
        """
        function Base.$fn(F::DiskFunv)
            isempty(F) && return F
            return _diskfunv_setcomponents(F, [$fn(c) for c in F.components])
        end
    end
end

"""Unary minus of a DISKFUNV (port of @diskfunv/uminus.m)."""
function uminus(F::DiskFunv)
    isempty(F) && return F
    return _diskfunv_setcomponents(F, [uminus(c) for c in F.components])
end
Base.:-(F::DiskFunv) = uminus(F)

"""Unary plus of a DISKFUNV (port of @diskfunv/uplus.m)."""
uplus(F::DiskFunv) = F
Base.:+(F::DiskFunv) = F

# -------------------------------------------------------- vector calculus ----
"""
    H = cross(F::DiskFunv, G::DiskFunv)

The (scalar) 2D cross product F1.*G2 - F2.*G1 of two DISKFUNVs (port of
@diskfunv/cross.m).
"""
function cross(F::DiskFunv, G::DiskFunv)
    if isempty(F) || isempty(G)
        return diskfunv()
    end
    Fc = F.components
    Gc = G.components
    return minus(times(Fc[1], Gc[2]), times(Fc[2], Gc[1]))   # 2D cross
end

"""
    f = curl(F::DiskFunv)

Curl of a DISKFUNV: the scalar DISKFUN diff(F2, 1) - diff(F1, 2) (port of
@diskfunv/curl.m).
"""
function curl(F::DiskFunv)
    if isempty(F)
        return diskfunv()
    end
    Fc = F.components
    return minus(diff(Fc[2], 1, 1), diff(Fc[1], 2, 1))
end

"""
    F = diff(F::DiskFunv, dim = 1, n = 1)

Derivative of each component of a DISKFUNV in x (dim = 1) or y (dim = 2)
(port of @diskfunv/diff.m).
"""
function Base.diff(F::DiskFunv, dim = 1, n = 1)
    if isempty(F)
        return F
    end
    if dim === nothing || (dim isa AbstractArray && isempty(dim))
        dim = 1
    end
    return _diskfunv_setcomponents(F, [diff(F.components[1], dim, n),
                                       diff(F.components[2], dim, n)])
end

"""G = diffx(F::DiskFunv, n = 1): `diff(F, 1, n)` (port of @diskfunv/diffx.m)."""
diffx(F::DiskFunv, n = 1) = diff(F, 1, n)

"""G = diffy(F::DiskFunv, n = 1): `diff(F, 2, n)` (port of @diskfunv/diffy.m)."""
diffy(F::DiskFunv, n = 1) = diff(F, 2, n)

"""
    f = divergence(F::DiskFunv)

Divergence of a DISKFUNV: diff(F1, 1) + diff(F2, 2) (port of
@diskfunv/divergence.m).
"""
function divergence(F::DiskFunv)
    if isempty(F)
        return diskfun()
    end
    Fc = F.components
    return plus(diff(Fc[1], 1), diff(Fc[2], 2))
end

"""f = div(F::DiskFunv): divergence of a DISKFUNV (port of @diskfunv/div.m)."""
Base.div(F::DiskFunv) = divergence(F)

"""
    G = divgrad(F::DiskFunv)

diff(F1, 1, 2) + diff(F2, 2, 2) (port of @diskfunv/divgrad.m).
"""
function divgrad(F::DiskFunv)
    if isempty(F)
        return diskfun()
    end
    Fc = F.components
    return plus(diff(Fc[1], 1, 2), diff(Fc[2], 2, 2))
end

"""
    f = dot(F::DiskFunv, G::DiskFunv)

Dot product of two DISKFUNVs: F1.*G1 + F2.*G2 (port of @diskfunv/dot.m).
"""
function dot(F::DiskFunv, G::DiskFunv)
    if isempty(F) || isempty(G)
        return diskfun()
    end
    Fc = F.components
    Gc = G.components
    return plus(times(Fc[1], Gc[1]), times(Fc[2], Gc[2]))
end

"""
    J = jacobian(F::DiskFunv)

Jacobian determinant of a DISKFUNV (port of @diskfunv/jacobian.m).
"""
function jacobian(F::DiskFunv)
    if isempty(F)
        return diskfun()
    end
    Fx = diff(F, 1)
    Fy = diff(F, 2)
    Fxc = Fx.components
    Fyc = Fy.components
    return minus(times(Fxc[1], Fyc[2]), times(Fyc[1], Fxc[2]))
end

"""
    L = laplacian(F::DiskFunv)

Vector Laplacian of a DISKFUNV (port of @diskfunv/laplacian.m).
"""
function laplacian(F::DiskFunv)
    if isempty(F)
        return diskfunv()
    end
    return plus(diff(F, 1, 2), diff(F, 2, 2))
end

# ------------------------------------------------------------- evaluation ----
"""
    feval(F::DiskFunv, x, y)
    feval(F::DiskFunv, theta, r, "polar")

Evaluate a DISKFUNV: a 2 x length(x) matrix (port of @diskfunv/feval.m).
"""
function feval(F::DiskFunv, x, y, varargin...)
    if isempty(F)
        return Float64[]
    end
    nF = F.nComponents
    v1 = feval(F.components[1], x, y, varargin...)
    v2 = feval(F.components[2], x, y, varargin...)
    T = promote_type(eltype(v1), eltype(v2), Float64)
    vals = zeros(T, nF, length(x))
    vals[1, :] = vec([v1;])
    vals[2, :] = vec([v2;])
    return vals
end

"""
    get(F::DiskFunv, prop)

GET method for DISKFUNV objects (port of @diskfunv/get.m): "components",
"nComponents" or "isTransposed".
"""
function get(f::DiskFunv, propName)
    p = String(propName)
    if p == "components"
        return f.components
    elseif p == "nComponents"
        return f.nComponents
    elseif p == "isTransposed"
        return f.isTransposed
    else
        cheb_error("DISKFUN:DISKFUNV:get:propName", "$p is not a valid DSIKFUNV property.")
    end
end

"""
    F(k), F(x, y), F(theta, r, "polar"), F.prop

Port of @diskfunv/subsref.m: `F(1)` and `F(2)` are the components, `F(x,
y, ...)` evaluates (see `feval`).
"""
function (F::DiskFunv)(x)
    if isempty(F)
        return Float64[]
    end
    if x isa _DfvNum
        if all(x .== 1)
            return F.components[1]
        elseif all(x .== 2)
            return F.components[2]
        else
            cheb_error("CHEBFUN:DISKFUNV:subsref:index",
                       "DISKFUNV only contains two components")
        end
    end
    cheb_error("CHEBFUN:DISKFUNV:subsref:unexpectedType", "Unexpected index.")
end
function (F::DiskFunv)(x, y, varargin...)
    if isempty(F)
        return Float64[]
    end
    return feval(F, x, y, varargin...)
end
Base.getindex(F::DiskFunv, k) = F(k)
Base.getindex(F::DiskFunv, x, y, varargin...) = F(x, y, varargin...)

function subsref(F::DiskFunv, typ::AbstractString, subs...)
    if typ == "()"
        return F(subs...)
    elseif typ == "."
        return get(F, subs[1])
    else
        cheb_error("CHEBFUN:DISKFUNV:subsref:unexpectedType",
                   "??? Unexpected index.type of $typ")
    end
end

"""
    horzcat(F::DiskFunv, ...)

Horizontal concatenation of DISKFUNV objects is not supported (port of
@diskfunv/horzcat.m).
"""
horzcat(F::DiskFunv, varargin...) =
    cheb_error("CHEBFUN:DISKFUNV:horzcat:notSupported",
               "Horizontal concatenation of DISKFUNV objects is not supported.")
Base.hcat(F::DiskFunv, varargin...) = horzcat(F, varargin...)

"""
    isequal(F::DiskFunv, G::DiskFunv)

Equality of two DISKFUNV objects (MATLAB's built-in ISEQUAL for objects:
all properties equal, the components compared with DISKFUN isequal).
"""
function Base.isequal(F::DiskFunv, G::DiskFunv)
    return F.isTransposed == G.isTransposed && F.nComponents == G.nComponents &&
           F.domain == G.domain && length(F.components) == length(G.components) &&
           all(isequal(F.components[j], G.components[j]) for j in eachindex(F.components))
end

"""
    isempty(F::DiskFunv)

True for an empty DISKFUNV (port of @diskfunv/isempty.m).
"""
function Base.isempty(F::DiskFunv)
    if isempty(F.components)
        return true
    end
    return all(isempty, F.components)
end

"""
    box = minandmax2est(F::DiskFunv, N = 33)

Estimates of the minimum and maximum of each component of a DISKFUNV:
`[min1, max1, min2, max2]` (port of @diskfunv/minandmax2est.m).
"""
function minandmax2est(f::DiskFunv, N = nothing)
    box = Float64[]
    if isempty(f)
        return box
    end
    if N === nothing || (N isa AbstractArray && isempty(N))
        N = 33
    end
    for jj in 1:2
        box = vcat(box, vec(minandmax2est(f.components[jj], N)))
    end
    return box
end

"""
    v = norm(F::DiskFunv)

Frobenius norm of a DISKFUNV (port of @diskfunv/norm.m).
"""
function norm(F::DiskFunv)
    if isempty(F)
        return Float64[]
    end
    return sqrt(msum(svdvals(F.components[1]) .^ 2) + msum(svdvals(F.components[2]) .^ 2))
end

"""
    r = roots(F::DiskFunv)

Common zeros of the two components of a DISKFUNV (port of
@diskfunv/roots.m).
"""
function roots(F::DiskFunv, varargin...)
    if isempty(F)
        return Float64[]
    end
    return roots(F.components[1], F.components[2], varargin...)
end

"""
    size(F::DiskFunv)          -> (K, M, N)
    size(F::DiskFunv, dim)

Size of a DISKFUNV (port of @diskfunv/size.m): `(2, Inf, Inf)` for a column
DISKFUNV and `(Inf, Inf, 2)` for a transposed one; `()` for an empty one.
"""
function Base.size(F::DiskFunv)
    isempty(F) && return ()
    return _diskfunv_size(F)
end
function Base.size(F::DiskFunv, dim::Integer)
    isempty(F) && return Float64[]
    K, M, N = _diskfunv_size(F)
    if dim == 1
        return K
    elseif dim == 2
        return M
    elseif dim == 3
        return N
    else
        cheb_error("CHEBFUN:DISKFUNV:size:dim", "Unrecognised dimension.")
    end
end
function _diskfunv_size(F::DiskFunv)
    nF = F.nComponents
    if !F.isTransposed
        return (Float64(nF), Inf, Inf)
    else
        return (Inf, Inf, Float64(nF))
    end
end

"""
    F.'  /  transpose(F::DiskFunv)

Transpose of a DISKFUNV (port of @diskfunv/transpose.m).
"""
function Base.transpose(F::DiskFunv)
    F = copy(F)
    F.isTransposed = !F.isTransposed
    return F
end

"""
    F'  /  ctranspose(F::DiskFunv)

Conjugate transpose of a DISKFUNV (port of @diskfunv/ctranspose.m).
"""
ctranspose(F::DiskFunv) = conj(transpose(F))
Base.adjoint(F::DiskFunv) = ctranspose(F)

"""
    vscale(F::DiskFunv)

Vertical scale of a DISKFUNV: the largest vertical scale of its components
(port of @diskfunv/vscale.m).
"""
vscale(F::DiskFunv) = mmaximum([vscale(F.components[1]), vscale(F.components[2])])

# ------------------------------------------------------------ arithmetic -----
"""
    plus(F, G)  /  F + G

Plus for DISKFUNV objects (port of @diskfunv/plus.m): G may be a DISKFUNV,
a DISKFUN (added to each component), a scalar, or a vector with one entry
per component.
"""
function _diskfunv_plus(F, G)
    if _diskfunv_isempty(F) || _diskfunv_isempty(G)
        return diskfunv()
    end
    if !(F isa DiskFunv)
        return plus(G, F)
    end
    nF = F.nComponents
    if G isa _DfvNum                      # DISKFUNV + DOUBLE
        if length(G) == 1                 # DISKFUNV + SCALAR
            g = G isa Number ? G : first(G)
            return _diskfunv_setcomponents(F, [plus(F.components[1], g),
                                               plus(F.components[2], g)])
        elseif length(G) == nF            # DISKFUNV + MATRIX
            return _diskfunv_setcomponents(F, [plus(F.components[1], G[1]),
                                               plus(F.components[2], G[2])])
        else
            cheb_error("CHEBFUN:DISKFUNV:plus:doubleSize", "Dimension mismatch.")
        end
    elseif G isa DiskFun                  # DISKFUNV + DISKFUN
        return _diskfunv_setcomponents(F, [plus(F.components[1], G),
                                           plus(F.components[2], G)])
    elseif G isa DiskFunv                 # DISKFUNV + DISKFUNV
        if G.isTransposed != F.isTransposed
            cheb_error("CHEBFUN:DISKFUNV:plus:transposed", "Dimension mismatch.")
        end
        return _diskfunv_setcomponents(F, [plus(F.components[1], G.components[1]),
                                           plus(F.components[2], G.components[2])])
    else
        cheb_error("CHEBFUN:DISKFUNV:plus:type", "Unrecongized input arguments")
    end
end
plus(F::DiskFunv, G::Union{_DfvArg,Nothing}) = _diskfunv_plus(F, G)
plus(F::Union{_DfvNum,DiskFun,Nothing}, G::DiskFunv) = _diskfunv_plus(G, F)

"""
    minus(F, G)  /  F - G

Minus for DISKFUNV objects (port of @diskfunv/minus.m): F + (-G).
"""
minus(F::DiskFunv, G::_DfvArg) = plus(F, G isa _DfvNum ? -G : uminus(G))
minus(F::Union{_DfvNum,DiskFun}, G::DiskFunv) = plus(F, uminus(G))

Base.:+(F::DiskFunv, G::_DfvArg) = plus(F, G)
Base.:+(F::Union{_DfvNum,DiskFun}, G::DiskFunv) = plus(F, G)
Base.:-(F::DiskFunv, G::_DfvArg) = minus(F, G)
Base.:-(F::Union{_DfvNum,DiskFun}, G::DiskFunv) = minus(F, G)

"""
    times(F, G)  /  F .* G

Componentwise multiplication for DISKFUNV objects (port of
@diskfunv/times.m): G may be a DISKFUNV, a DISKFUN, a scalar or a vector
with one entry per component.
"""
function _diskfunv_times(F, G)
    if _diskfunv_isempty(F) || _diskfunv_isempty(G)
        return diskfunv()
    end
    if !(F isa DiskFunv)
        return times(G, F)
    end
    nF = F.nComponents
    if G isa _DfvNum                     # DISKFUNV.*double
        if length(G) == 1                # DISKFUNV.*scalar
            scalar = G isa Number ? G : first(G)
            return _diskfunv_setcomponents(F, [times(F.components[1], scalar),
                                               times(F.components[2], scalar)])
        elseif size(G, 1) == nF || (F.isTransposed && size(G, 2) == nF)
            # (MATLAB multiplies the first component by G(2) for the second
            # component, an evident typo; the intent is ported.)
            return _diskfunv_setcomponents(F, [times(F.components[1], G[1]),
                                               times(F.components[2], G[2])])
        else
            cheb_error("CHEBFUN:DISKFUNV:times:double",
                       "DISKFUNV and double size mismatch.")
        end
    elseif G isa DiskFunv                # DISKFUNV . * DISKFUNV
        return _diskfunv_setcomponents(F, [times(F.components[1], G.components[1]),
                                           times(F.components[2], G.components[2])])
    elseif G isa DiskFun                 # DISKFUN * DISKFUNV
        return _diskfunv_setcomponents(F, [times(F.components[1], G),
                                           times(F.components[2], G)])
    else
        cheb_error("CHEBFUN:DISKFUNV:times:inputs", "Unrecognized input arguments.")
    end
end
times(F::DiskFunv, G::Union{_DfvArg,Nothing}) = _diskfunv_times(F, G)
times(F::Union{_DfvNum,DiskFun,Nothing}, G::DiskFunv) = _diskfunv_times(G, F)

"""
    mtimes(F, G)  /  F * G

Matrix multiplication for DISKFUNV objects (port of @diskfunv/mtimes.m):
scalar * DISKFUNV, matrix * column DISKFUNV, DISKFUNV * scalar, the dot
product F' * G of a transposed and a column DISKFUNV, and DISKFUN * DISKFUNV.
"""
function _diskfunv_mtimes(F, G)
    if _diskfunv_isempty(F) || _diskfunv_isempty(G)
        return diskfunv()
    end

    if F isa DiskFunv && !(G isa DiskFunv)
        if F.isTransposed
            return mtimes(_diskfunv_mtranspose(G), transpose(F))
        end
    end

    if G isa DiskFunv && !(F isa DiskFunv)
        if G.isTransposed
            return _diskfunv_mtranspose(mtimes(transpose(G), _diskfunv_mtranspose(F)))
        end
    end

    if F isa _DfvNum                         # doubles * DISKFUNV
        if length(F) == 1                    # scalar * DISKFUNV
            c = F isa Number ? F : first(F)
            return _diskfunv_setcomponents(G, [mtimes(c, G.components[j]) for j in 1:G.nComponents])
        elseif size(F, 2) == G.nComponents   # matrix * column DISKFUNV
            vec_ = F isa AbstractVector ? reshape(F, 1, :) : F
            nG = G.nComponents
            if size(vec_, 1) == 1
                out = mtimes(vec_[1, 1], G.components[1])
                for jj in 2:nG
                    out = plus(out, mtimes(vec_[1, jj], G.components[jj]))
                end
                return out
            else
                store = Any[]
                for jj in 1:size(vec_, 1)
                    push!(store, mtimes(vec_[jj:jj, :], G))
                end
                return diskfunv(store)
            end
        else
            cheb_error("DISKFUN:diskfunv:mtimes:double1", "Dimension mismatch.")
        end
    elseif G isa _DfvNum                     # DISKFUNV * double
        if length(G) == 1                    # DISKFUNV * scalar
            return mtimes(G, F)
        else
            cheb_error("DISKFUN:DISKFUNV:mtimes:double2", "DISKFUNV and double size mismatch.")
        end
    elseif F isa DiskFunv && G isa DiskFunv  # dot product if dimensions are right.
        if F.isTransposed && !G.isTransposed
            return dot(F, G)
        else
            cheb_error("DISKFUN:diskfunv:mtimes:sizes", "Dimensions mismatch.")
        end
    elseif F isa DiskFunv && G isa DiskFun
        return mtimes(G, F)
    elseif F isa DiskFun && G isa DiskFunv
        # (MATLAB: @separableApprox/mtimes with a DISKFUNV argument.)
        return _diskfunv_setcomponents(G, [times(F, G.components[j]) for j in 1:G.nComponents])
    else
        cheb_error("DISKFUN:DISKFUNV:mtimes:inputs",
                   "DISKFUNV can only mtimes to DISKFUNV or double")
    end
end
mtimes(F::DiskFunv, G::Union{_DfvArg,Nothing}) = _diskfunv_mtimes(F, G)
mtimes(F::Union{_DfvNum,Nothing}, G::DiskFunv) = _diskfunv_mtimes(F, G)
mtimes(F::DiskFun, G::DiskFunv) = _diskfunv_mtimes(F, G)
Base.:*(F::DiskFunv, G::_DfvArg) = mtimes(F, G)
Base.:*(F::Union{_DfvNum,DiskFun}, G::DiskFunv) = mtimes(F, G)

# MATLAB x.' of a number or an array (a Julia Vector is a column).
_diskfunv_mtranspose(x::Number) = x
_diskfunv_mtranspose(x::AbstractVector) = reshape(collect(x), 1, :)
_diskfunv_mtranspose(x::AbstractMatrix) = permutedims(x)
_diskfunv_mtranspose(x) = transpose(x)

"""
    rdivide(F, G)  /  F ./ G

Componentwise right divide for DISKFUNV objects (port of
@diskfunv/rdivide.m).
"""
function _diskfunv_rdivide(F, G)
    if _diskfunv_isempty(F) || _diskfunv_isempty(G)
        return diskfunv()
    end
    if F isa DiskFunv && G isa DiskFunv
        return _diskfunv_setcomponents(F, [rdivide(F.components[1], G.components[1]),
                                           rdivide(F.components[2], G.components[2])])
    elseif F isa DiskFunv && (G isa DiskFun || G isa _DfvNum)
        return _diskfunv_setcomponents(F, [rdivide(F.components[1], G),
                                           rdivide(F.components[2], G)])
    elseif G isa DiskFunv && (F isa DiskFun || F isa _DfvNum)
        return _diskfunv_setcomponents(G, [rdivide(F, G.components[1]),
                                           rdivide(F, G.components[2])])
    else
        cheb_error("CHEBFUN:DISKFUNV:rdivide:inputs", "Unrecognized input arguments.")
    end
end
rdivide(F::DiskFunv, G::Union{_DfvArg,Nothing}) = _diskfunv_rdivide(F, G)
rdivide(F::Union{_DfvNum,DiskFun,Nothing}, G::DiskFunv) = _diskfunv_rdivide(F, G)

"""
    ldivide(F, G)  /  F .\\ G

Componentwise left divide for DISKFUNV objects (port of
@diskfunv/ldivide.m).
"""
function _diskfunv_ldivide(F, G)
    if _diskfunv_isempty(F) || _diskfunv_isempty(G)
        return diskfunv()
    end
    if F isa _DfvNum                           # DOUBLE .\ DISKFUNV
        return _diskfunv_setcomponents(G, [ldivide(F, c) for c in G.components])
    elseif G isa _DfvNum                       # DISKFUNV .\ DOUBLE
        # (MATLAB sets Fc = F.nComponents here, an evident typo; the intent
        # is ported.)
        return _diskfunv_setcomponents(F, [ldivide(c, G) for c in F.components])
    else                                       # DISKFUNV.\DISKFUNV
        nF = F.nComponents
        nG = G.nComponents
        if nF != nG
            cheb_error("DISKFUN:DISKFUNV:ldivide:dimensionMismatch",
                       "DISKFUNV do not have the same number of components.")
        end
        return _diskfunv_setcomponents(F, [ldivide(F.components[j], G.components[j]) for j in 1:nF])
    end
end
ldivide(F::DiskFunv, G::Union{_DfvNum,DiskFunv,Nothing}) = _diskfunv_ldivide(F, G)
ldivide(F::Union{_DfvNum,Nothing}, G::DiskFunv) = _diskfunv_ldivide(F, G)

"""
    mldivide(a, F)  /  a \\ F

Left divide of a DISKFUNV by a scalar (port of @diskfunv/mldivide.m).
"""
function mldivide(a::Union{_DfvNum,Nothing,DiskFun,DiskFunv}, F::DiskFunv)
    if _diskfunv_isempty(a) || isempty(F)
        return diskfunv()
    end
    if !(a isa _DfvNum)
        cheb_error("DISKFUN:DISKFUNV:mldivide:nonScalar", "Division must be by a scalar.")
    end
    return _diskfunv_setcomponents(F, [mldivide(a, F.components[1]), mldivide(a, F.components[2])])
end
Base.:\(a::Union{_DfvNum,DiskFun,DiskFunv}, F::DiskFunv) = mldivide(a, F)

"""
    mrdivide(F, a)  /  F / a

Right divide of a DISKFUNV by a scalar (port of @diskfunv/mrdivide.m).
"""
function mrdivide(F::DiskFunv, a::Union{_DfvNum,Nothing,DiskFun,DiskFunv})
    if isempty(F) || _diskfunv_isempty(a)
        return diskfunv()
    end
    if !(a isa _DfvNum)
        cheb_error("CHEBFUN:DISKFUNV:mrdivide:nonScalar", "Division must be scalar valued.")
    end
    return _diskfunv_setcomponents(F, [mrdivide(F.components[1], a), mrdivide(F.components[2], a)])
end
Base.:/(F::DiskFunv, a::Union{_DfvNum,DiskFun,DiskFunv}) = mrdivide(F, a)

"""
    power(F, G)  /  F .^ G

Componentwise power for DISKFUNV objects (port of @diskfunv/power.m): a
scalar to the DISKFUNV power, or a DISKFUNV to a scalar power.
"""
function _diskfunv_power(F, G)
    if _diskfunv_isempty(F) || _diskfunv_isempty(G)
        return diskfunv()
    end
    if F isa _DfvNum                        # scalar . ^ DISKFUNV
        if length(F) == 1
            scalar = F isa Number ? F : first(F)
            return _diskfunv_setcomponents(G, [power(scalar, G.components[1]),
                                               power(scalar, G.components[2])])
        else
            cheb_error("CHEBFUN:DISKFUNV:power:double", "Dimension mismatch.")
        end
    elseif G isa _DfvNum                    # DISKFUNV . ^ scalar
        if length(G) == 1
            scalar = G isa Number ? G : first(G)
            return _diskfunv_setcomponents(F, [power(F.components[1], scalar),
                                               power(F.components[2], scalar)])
        else
            cheb_error("CHEBFUN:DISKFUNV:power:double", "DISKFUNV and scalar dimension mismatch.")
        end
    elseif F isa DiskFunv && G isa DiskFunv  # DISKFUNV.^DISKFUNV
        cheb_error("CHEBFUN:DISKFUNV:power:size", "DISKFUNV dimension mismatch.")
    else  # error
        cheb_error("CHEBFUN:DISKFUNV:power:inputs", "Unrecognized input arguments.")
    end
end
power(F::DiskFunv, G::Union{_DfvArg,Nothing}) = _diskfunv_power(F, G)
power(F::Union{_DfvNum,DiskFun,Nothing}, G::DiskFunv) = _diskfunv_power(F, G)
Base.:^(F::DiskFunv, n::Number) = power(F, n)

# ------------------------------------------------------------------ display --
function Base.show(io::IO, F::DiskFunv)
    if isempty(F)
        print(io, "empty diskfunv\n\n")
        return
    end
    print(io, "diskfunv object containing\n\n")
    for j in 1:F.nComponents
        show(io, F.components[j])
    end
end
Base.show(io::IO, ::MIME"text/plain", F::DiskFunv) = show(io, F)

# Compositions f(G) of a CHEBFUN2 / CHEBFUN2V f with a DISKFUNV (see
# @separableApprox/subsref.m, @chebfun2v/subsref.m; DISKFUN objects are
# SEPARABLEAPPROX objects and handled there).
_sa_iscomposable(::DiskFunv) = true
