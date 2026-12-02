# Ports of the @spherefunv methods (all files of @spherefunv except the
# constructor spherefunv.m and isempty.m, which are in spherefunv.jl).
#
# Mixed SPHEREFUN / SPHEREFUNV arithmetic: in MATLAB `f .* F`, `f + F`,
# `f * F` with a SPHEREFUN f on the left dispatch to the SPHEREFUN methods
# (which do not know SPHEREFUNV and throw), although the SPHEREFUNV methods
# handle the swapped order.  Julia dispatches on both arguments, so here the
# SPHEREFUNV methods are used for both orders (see the docstrings).

# Eager broadcasting (MATLAB elementwise operators), see src/compat/broadcast.jl.
chebbroadcastable(::Type{SphereFunv}) = true
Base.BroadcastStyle(::Type{SphereFunv}) = ChebStyle()
Base.broadcastable(F::SphereFunv) = F

# Numeric arguments (MATLAB doubles).
const _SphvNum = Union{Number,AbstractArray{<:Number}}
# Arguments of the Julia operators with a SPHEREFUNV.
const _SphvArg = Union{Number,AbstractArray{<:Number},SphereFun,SphereFunv}

# MATLAB isempty of an argument (number, array, object, []).
_spherefunv_isempty(x) = x === nothing || (x isa AbstractArray && isempty(x)) ||
    (x isa Union{SeparableApprox,SphereFunv} && isempty(x))

# MATLAB uminus of a number, an array or an object.
_spherefunv_uminus(g::_SphvNum) = -g
_spherefunv_uminus(g) = uminus(g)

# MATLAB x.' of a number or an array (a Julia Vector is a column).
_spherefunv_mtranspose(x::Number) = x
_spherefunv_mtranspose(x::AbstractVector) = reshape(collect(x), 1, :)
_spherefunv_mtranspose(x::AbstractMatrix) = permutedims(x)
_spherefunv_mtranspose(x) = transpose(x)

# A copy of a SPHEREFUNV with its own vector of components (value semantics:
# assigning F.components[j] must not change the argument).
_spherefunv_copy(F::SphereFunv) = SphereFunv(copy(F.components), F.isTransposed)

# A copy of F with the components replaced (value semantics).
function _spherefunv_setcomponents(F::SphereFunv, comps)
    F = _spherefunv_copy(F)
    F.components = collect(Any, comps)
    return F
end

# Is x an object of a type that may not be ported yet (chebfun3, ...)?
_spherefunv_isa(x, name::Symbol) =
    isdefined(@__MODULE__, name) && x isa getfield(@__MODULE__, name)

# ------------------------------------------------------------------ vscale ---
"""
    vscale(F::SphereFunv)

Vertical scale of a SPHEREFUNV: the largest vertical scale of its three
components (port of @spherefunv/vscale.m).
"""
function vscale(F::SphereFunv)
    return maximum([vscale(F.components[1]), vscale(F.components[2]),
                    vscale(F.components[3])])
end

# ---------------------------------------------------------- coefficients -----
"""
    X, Y, Z = coeffs2(F::SphereFunv)
    X, Y, Z = coeffs2(F::SphereFunv, m, n)

2D Fourier coefficients of the three components of a SPHEREFUNV (port of
@spherefunv/coeffs2.m); the arguments `m, n` are passed to `coeffs2` of
each SPHEREFUN component.  Returns `()` for an empty SPHEREFUNV.
"""
function coeffs2(f::SphereFunv, varargin...)
    if isempty(f)
        return ()
    end
    F1 = f.components[1]
    F2 = f.components[2]
    F3 = f.components[3]
    if isempty(varargin)
        return coeffs2(F1), coeffs2(F2), coeffs2(F3)
    else
        return coeffs2(F1, varargin...), coeffs2(F2, varargin...), coeffs2(F3, varargin...)
    end
end

"""
    F = spherefunv_coeffs2spherefunv(X, Y, Z)

The SPHEREFUNV whose components have the 2D Fourier coefficients X, Y and Z
(port of the static method spherefunv.coeffs2spherefunv).
"""
function spherefunv_coeffs2spherefunv(X, Y, Z)
    U = spherefun_coeffs2spherefun(X)
    V = spherefun_coeffs2spherefun(Y)
    W = spherefun_coeffs2spherefun(Z)
    return spherefunv(U, V, W)
end

"""
    X, Y, Z = spherefunv_coeffs2vals(U, V, W)

Convert three matrices of 2D Fourier coefficients to values on the
doubled-up tensor grid (port of the static method spherefunv.coeffs2vals).
Also `coeffs2vals(SphereFunv, U, V, W)`.
"""
function spherefunv_coeffs2vals(U, V, W)
    X = spherefun_coeffs2vals(U)
    Y = spherefun_coeffs2vals(V)
    Z = spherefun_coeffs2vals(W)
    return X, Y, Z
end
coeffs2vals(::Type{SphereFunv}, U, V, W) = spherefunv_coeffs2vals(U, V, W)

"""
    U, V, W = spherefunv_vals2coeffs(X, Y, Z)

Convert three matrices of values on the doubled-up tensor grid to 2D
Fourier coefficients (port of the static method spherefunv.vals2coeffs).
Also `vals2coeffs(SphereFunv, X, Y, Z)`.
"""
function spherefunv_vals2coeffs(X, Y, Z)
    U = spherefun_vals2coeffs(X)
    V = spherefun_vals2coeffs(Y)
    W = spherefun_vals2coeffs(Z)
    return U, V, W
end
vals2coeffs(::Type{SphereFunv}, X, Y, Z) = spherefunv_vals2coeffs(X, Y, Z)

"""
    N = spherefunv_unormal()
    N = spherefunv_unormal(dom)

The unit normal vector field (x, y, z) to the sphere as a SPHEREFUNV (port
of the static method spherefunv.unormal).  `dom` is a 4-vector (default
`[-pi, pi, 0, pi]`).
"""
function spherefunv_unormal(dom = nothing)
    if dom === nothing || (dom isa AbstractArray && isempty(dom))
        dom = [-pi, pi, 0, pi]
    end
    if length(dom) != 4
        cheb_error("SPHEREFUN:SPHEREFUNV:normal:domain",
                   "Domain for the unit vector is incorrect.  It should be a " *
                   "double vector with 4 components.")
    end
    x = spherefun((x, y, z) -> x, dom)
    y = spherefun((x, y, z) -> y, dom)
    z = spherefun((x, y, z) -> z, dom)
    return spherefunv(x, y, z)
end

# ----------------------------------------------------------------- compose ---
"""
    compose(F::SphereFunv, op)

Composition of a SPHEREFUNV with a CHEBFUN3 (a SPHEREFUN `op(F1, F2, F3)`)
or a CHEBFUN3V with three components (a SPHEREFUNV) (port of
@spherefunv/compose.m).  The image of F must be contained in the domain of
op.
"""
function compose(f::SphereFunv, op)
    # Empty check.  (MATLAB assigns the empty result but does not return,
    # so that it then errors; the evident intent is ported.)
    if isempty(f) || _spherefunv_isempty(op)
        if _spherefunv_isa(op, :ChebFun3v)
            return spherefunv()
        else
            return spherefun()
        end
    end

    if _spherefunv_isa(op, :ChebFun3)
        # Extract the components:
        f1 = f.components[1]
        f2 = f.components[2]
        f3 = f.components[3]
        # Check that image(f) is contained in domain(op).
        rangef = minandmax2est(f)              # Estimate of image(f).
        tol = 100 * chebfun2eps() * max(vscale(f), vscale(op)) *
              norm(f1.domain, Inf)             # Tolerance.
        if !isSubset(rangef, op.domain, tol)
            cheb_error("CHEBFUN:SPHEREFUNV:COMPOSE:DomainMismatch3",
                       "OP(F) is not defined, since image(F) is not contained in domain(OP).")
        end
        # Call constructor:
        return spherefun(VecOp((x, y, z) -> feval(op, feval(f1, x, y, z), feval(f2, x, y, z),
                                                  feval(f3, x, y, z))))
    elseif _spherefunv_isa(op, :ChebFun3v)
        if op.nComponents != 3
            cheb_error("CHEBFUN:SPHEREFUNV:compose:nComponents",
                       "CHEBFUN3V(SPHEREFUNV) is defined for CHEBFUN3V objects with 3 components.")
        end
        # Extract the components:
        op1 = op.components[1]
        op2 = op.components[2]
        op3 = op.components[3]
        f1 = f.components[1]
        f2 = f.components[2]
        f3 = f.components[3]
        # Check that image(f) is contained in domain(op).
        rangef = minandmax2est(f)              # Estimate of image(f).
        tol = 100 * chebfun2eps() * max(vscale(f), vscale(op)) *
              norm(f1.domain, Inf)             # Tolerance.
        if !isSubset(rangef, op1.domain, tol)
            cheb_error("CHEBFUN:SPHEREFUNV:COMPOSE:DomainMismatch3v",
                       "OP(F) is not defined, since image(F) is not contained in domain(OP).")
        end
        # Call constructor:
        return spherefunv(
            VecOp((x, y, z) -> feval(op1, feval(f1, x, y, z), feval(f2, x, y, z), feval(f3, x, y, z))),
            VecOp((x, y, z) -> feval(op2, feval(f1, x, y, z), feval(f2, x, y, z), feval(f3, x, y, z))),
            VecOp((x, y, z) -> feval(op3, feval(f1, x, y, z), feval(f2, x, y, z), feval(f3, x, y, z))))
    else
        cheb_error("CHEBFUN:SPHEREFUNV:COMPOSE:OP",
                   "Can compose a SPHEREFUNV with a CHEBFUN3 or CHEBFUN3V.")
    end
end

# ------------------------------------------------------ real, imag, conj -----
"""
    conj(F::SphereFunv)

Complex conjugate of each component of a SPHEREFUNV (port of
@spherefunv/conj.m).
"""
function conj(F::SphereFunv)
    isempty(F) && return F
    return _spherefunv_setcomponents(F, [conj(c) for c in F.components])
end

"""
    real(F::SphereFunv)

Real part of each component of a SPHEREFUNV (port of @spherefunv/real.m).
"""
function real(F::SphereFunv)
    isempty(F) && return F
    return _spherefunv_setcomponents(F, [real(c) for c in F.components])
end

"""
    imag(F::SphereFunv)

Imaginary part of each component of a SPHEREFUNV (port of
@spherefunv/imag.m).
"""
function imag(F::SphereFunv)
    isempty(F) && return F
    return _spherefunv_setcomponents(F, [imag(c) for c in F.components])
end

# ---------------------------------------------------- transpose, uminus ------
"""
    transpose(F::SphereFunv)

Swap a column SPHEREFUNV to a row SPHEREFUNV and vice versa (port of
@spherefunv/transpose.m).
"""
function transpose(F::SphereFunv)
    F = _spherefunv_copy(F)
    F.isTransposed = !F.isTransposed
    return F
end

"""
    ctranspose(F::SphereFunv)  /  F'

Conjugate transpose of a SPHEREFUNV (port of @spherefunv/ctranspose.m).
"""
function ctranspose(F::SphereFunv)
    F = transpose(F)
    return conj(F)
end
adjoint(F::SphereFunv) = ctranspose(F)

"""
    uminus(F::SphereFunv)  /  -F

Negate each component of a SPHEREFUNV (port of @spherefunv/uminus.m).
"""
function uminus(F::SphereFunv)
    isempty(F) && return F
    return _spherefunv_setcomponents(F, [uminus(c) for c in F.components])
end

"""uplus(F::SphereFunv): unary plus (port of @spherefunv/uplus.m)."""
uplus(F::SphereFunv) = F

# -------------------------------------------------------------------- plus ---
"""
    plus(F, G)  /  F + G

Plus for SPHEREFUNV objects (port of @spherefunv/plus.m).  G may be a
SPHEREFUNV with the same orientation, a SPHEREFUN (added to each component),
a scalar, or a vector with three entries (one per component).  `G + F` is
`F + G` (also for a SPHEREFUN G, where MATLAB dispatches to the SPHEREFUN
method, which throws).
"""
function plus(F::SphereFunv, G)
    # Empty check:
    if isempty(F) || _spherefunv_isempty(G)
        return spherefunv()
    end
    F = _spherefunv_copy(F)
    if G isa _SphvNum                       # SPHEREFUNV + DOUBLE
        if length(G) == 1                   # SPHEREFUNV + SCALAR
            g = G isa Number ? G : first(G)
            for jj in 1:3
                F.components[jj] = plus(F.components[jj], g)
            end
        elseif length(G) == 3               # SPHEREFUNV + MATRIX
            for jj in 1:3
                F.components[jj] = plus(F.components[jj], G[jj])
            end
        else
            cheb_error("SPHEREFUN:SPHEREFUNV:plus:doubleSize", "Dimension mismatch.")
        end
    elseif G isa SphereFun                  # SPHEREFUNV + SPHEREFUN
        for jj in 1:3
            F.components[jj] = plus(F.components[jj], G)
        end
    elseif G isa SphereFunv                 # SPHEREFUNV + SPHEREFUNV
        if G.isTransposed != F.isTransposed
            cheb_error("SPHEREFUN:SPHEREFUNV:plus:transposed", "Dimension mismatch.")
        end
        for jj in 1:3                       # Add each component together
            F.components[jj] = plus(F.components[jj], G.components[jj])
        end
    else
        cheb_error("SPHEREFUN:SPHEREFUNV:plus:type", "Unrecongized input arguments.")
    end
    return F
end
plus(F::SphereFunv, G::SphereFun) = invoke(plus, Tuple{SphereFunv,Any}, F, G)
plus(F::SphereFunv, G::SeparableApprox) = invoke(plus, Tuple{SphereFunv,Any}, F, G)
plus(F::_SphvNum, G::SphereFunv) = plus(G, F)
plus(F::SphereFun, G::SphereFunv) = plus(G, F)
# (Resolves the ambiguity with the CHEBMATRIX methods; an error.)
plus(F::SphereFunv, G::AbstractChebMatrix) = invoke(plus, Tuple{SphereFunv,Any}, F, G)

"""
    minus(F, G)  /  F - G

Minus for SPHEREFUNV objects (port of @spherefunv/minus.m): `plus(F, -G)`.
"""
minus(f::SphereFunv, g) = plus(f, _spherefunv_uminus(g))
minus(f::SphereFunv, g::SphereFun) = plus(f, uminus(g))
minus(f::SphereFunv, g::SeparableApprox) = plus(f, uminus(g))
minus(f::_SphvNum, g::SphereFunv) = plus(f, uminus(g))
minus(f::SphereFun, g::SphereFunv) = plus(f, uminus(g))
minus(f::SphereFunv, g::AbstractChebMatrix) = plus(f, uminus(g))

+(F::SphereFunv, G::_SphvArg) = plus(F, G)
+(F::Union{Number,AbstractArray{<:Number},SphereFun}, G::SphereFunv) = plus(F, G)
+(F::SphereFunv) = uplus(F)
-(F::SphereFunv, G::_SphvArg) = minus(F, G)
-(F::Union{Number,AbstractArray{<:Number},SphereFun}, G::SphereFunv) = minus(F, G)
-(F::SphereFunv) = uminus(F)

# ------------------------------------------------------------------- times ---
"""
    times(F, G)  /  F .* G

Pointwise multiplication for SPHEREFUNV objects (port of
@spherefunv/times.m): componentwise with a SPHEREFUNV, each component with a
SPHEREFUN or a scalar, or with a vector of three entries one per
component.  `G .* F` is `F .* G`.
"""
function times(F::SphereFunv, G)
    # Empty check:
    if isempty(F) || _spherefunv_isempty(G)
        return spherefunv()
    end
    nF = 3
    F = _spherefunv_copy(F)
    if G isa _SphvNum                       # SPHEREFUNV.*double
        if length(G) == 1                   # SPHEREFUNV.*scalar
            scalar = G isa Number ? G : first(G)
            for jj in 1:nF
                F.components[jj] = times(F.components[jj], scalar)
            end
        elseif size(G, 1) == nF || (F.isTransposed && size(G, 2) == nF)
            for jj in 1:nF
                F.components[jj] = times(F.components[jj], G[jj])
            end
        else
            cheb_error("SPHEREFUN:SPHEREFUNV:times:double",
                       "SPHEREFUNV and double size mismatch.")
        end
    elseif G isa SphereFunv                 # SPHEREFUNV . * SPHEREFUNV
        for jj in 1:3
            F.components[jj] = times(F.components[jj], G.components[jj])
        end
    elseif G isa SphereFun                  # SPHEREFUN * SPHEREFUNV
        for jj in 1:nF
            F.components[jj] = times(F.components[jj], G)
        end
    else
        cheb_error("SPHEREFUN:SPHEREFUNV:times:inputs", "Unrecognized input arguments.")
    end
    return F
end
times(F::SphereFunv, G::SphereFun) = invoke(times, Tuple{SphereFunv,Any}, F, G)
times(F::SphereFunv, G::SeparableApprox) = invoke(times, Tuple{SphereFunv,Any}, F, G)
times(F::_SphvNum, G::SphereFunv) = times(G, F)
times(F::SphereFun, G::SphereFunv) = times(G, F)

# ------------------------------------------------------------------ mtimes ---
# This is the MATLAB method spherefunv/mtimes; one of F, G is a SPHEREFUNV.
function _spherefunv_mtimes(F, G)
    # Empty check:
    if _spherefunv_isempty(F) || _spherefunv_isempty(G)
        return spherefunv()
    end

    # If the SPHEREFUNV object is transposed, then compute (G.'*f.').'
    if F isa SphereFunv && !(G isa SphereFunv)
        if F.isTransposed
            return mtimes(_spherefunv_mtranspose(G), transpose(F))
        end
    end

    if G isa SphereFunv && !(F isa SphereFunv)
        if G.isTransposed
            return _spherefunv_mtranspose(mtimes(transpose(G), _spherefunv_mtranspose(F)))
        end
    end

    if F isa _SphvNum                       # doubles * SPHEREFUNV
        if length(F) == 1                   # scalar * SPHEREFUNV
            cnst = F isa Number ? F : first(F)
            H = _spherefunv_copy(G)
            for j in 1:3
                H.components[j] = mtimes(cnst, H.components[j])
            end
            return H
        elseif size(F, 2) == 3              # matrix * column SPHEREFUNV
            vec_ = F isa AbstractVector ? reshape(F, :, 1) : F
            if size(vec_, 1) == 1
                H = mtimes(vec_[1, 1], G.components[1])
                for jj in 2:3
                    H = plus(H, mtimes(vec_[1, jj], G.components[jj]))
                end
                return H
            else
                store = Any[]
                for jj in 1:size(vec_, 1)
                    push!(store, mtimes(vec_[jj:jj, :], G))
                end
                # (MATLAB calls spherefun(store) here, which errors; the
                # evident intent, a SPHEREFUNV, is ported.)
                return spherefunv(store)
            end
        else
            cheb_error("SPHEREFUN:SPHEREFUNV:mtimes:double1", "Dimension mismatch.")
        end
    elseif G isa _SphvNum                   # SPHEREFUNV * double
        if length(G) == 1                   # SPHEREFUNV * scalar
            return mtimes(G, F)
        else
            cheb_error("SPHEREFUN:SPHEREFUNV:mtimes:double2",
                       "SPHEREFUNV and double size mismatch.")
        end
    elseif F isa SphereFunv && G isa SphereFunv
        if F.isTransposed && !G.isTransposed
            return dot(F, G)
        else
            cheb_error("SPHEREFUN:SPHEREFUNV:mtimes:sizes", "Dimensions mismatch.")
        end
    elseif F isa SphereFunv && G isa SphereFun
        return mtimes(G, F)
    else
        cheb_error("SPHEREFUN:SPHEREFUNV:mtimes:inputs",
                   "SPHEREFUNV can only mtimes to SPHEREFUNV or double")
    end
end

"""
    mtimes(F, G)  /  F * G

Matrix multiplication for SPHEREFUNV objects (port of
@spherefunv/mtimes.m): scalar * SPHEREFUNV, a matrix with three columns
times a column SPHEREFUNV (a SPHEREFUN for a row vector, a SPHEREFUNV for a
3 x 3 matrix), a row SPHEREFUNV times a column SPHEREFUNV (the dot product),
and SPHEREFUNV * SPHEREFUN or SPHEREFUN * SPHEREFUNV (componentwise product,
as SEPARABLEAPPROX * CHEBFUN2V; MATLAB throws there).
"""
mtimes(F::SphereFunv, G) = _spherefunv_mtimes(F, G)
mtimes(F::SphereFunv, G::SeparableApprox) = _spherefunv_mtimes(F, G)
mtimes(F::_SphvNum, G::SphereFunv) = _spherefunv_mtimes(F, G)
mtimes(F::SphereFunv, G::AbstractChebMatrix) = _spherefunv_mtimes(F, G)
function mtimes(f::SphereFun, G::SphereFunv)
    # (The SEPARABLEAPPROX * CHEBFUN2V branch of @separableApprox/mtimes.m.)
    if isempty(f) || isempty(G)
        return spherefunv()
    end
    H = _spherefunv_copy(G)
    for jj in 1:3
        H.components[jj] = times(f, G.components[jj])
    end
    return H
end

*(F::SphereFunv, G::_SphvArg) = mtimes(F, G)
*(F::Union{Number,AbstractArray{<:Number},SphereFun}, G::SphereFunv) = mtimes(F, G)

# ----------------------------------------------------------------- divide ----
function _spherefunv_rdivide(F, G)
    # Empty check:
    if _spherefunv_isempty(F) || _spherefunv_isempty(G)
        return spherefunv()
    end
    if F isa SphereFunv && G isa SphereFunv
        F = _spherefunv_copy(F)
        for jj in 1:3
            F.components[jj] = rdivide(F.components[jj], G.components[jj])
        end
        return F
    elseif F isa SphereFunv && (G isa SphereFun || G isa _SphvNum)
        F = _spherefunv_copy(F)
        for jj in 1:3
            F.components[jj] = rdivide(F.components[jj], G)
        end
        return F
    elseif G isa SphereFunv && (F isa SphereFun || F isa _SphvNum)
        H = _spherefunv_copy(G)
        for jj in 1:3
            H.components[jj] = rdivide(F, H.components[jj])
        end
        return H
    else
        cheb_error("SPHEREFUN:SPHEREFUNV:rdivide:inputs", "Unrecognized input arguments.")
    end
end

"""
    rdivide(F, G)  /  F ./ G

Pointwise right divide for SPHEREFUNV objects (port of
@spherefunv/rdivide.m): componentwise for two SPHEREFUNV objects, each
component by a SPHEREFUN or a double, or a SPHEREFUN or double divided by
each component.
"""
rdivide(F::SphereFunv, G) = _spherefunv_rdivide(F, G)
rdivide(F::SphereFunv, G::SeparableApprox) = _spherefunv_rdivide(F, G)
rdivide(F::_SphvNum, G::SphereFunv) = _spherefunv_rdivide(F, G)
rdivide(F::SphereFun, G::SphereFunv) = _spherefunv_rdivide(F, G)

function _spherefunv_ldivide(F, G)
    if _spherefunv_isempty(F) || _spherefunv_isempty(G)
        return spherefunv()
    end
    if F isa _SphvNum                       # DOUBLE .\ SPHEREFUNV
        Gc = G.components
        H = _spherefunv_copy(G)
        for j in 1:3
            H.components[j] = ldivide(F, Gc[j])
        end
        return H
    elseif G isa _SphvNum                   # SPHEREFUNV .\ DOUBLE
        Fc = F.components
        H = _spherefunv_copy(F)
        for j in 1:3
            H.components[j] = ldivide(Fc[j], G)
        end
        return H
    else                                    # SPHEREFUNV .\ SPHEREFUNV
        H = _spherefunv_copy(F)
        for j in 1:3
            H.components[j] = ldivide(F.components[j], G.components[j])
        end
        return H
    end
end

"""
    ldivide(F, G)  /  F .\\ G

Pointwise left divide for SPHEREFUNV objects (port of
@spherefunv/ldivide.m): DOUBLE .\\ SPHEREFUNV, SPHEREFUNV .\\ DOUBLE and
SPHEREFUNV .\\ SPHEREFUNV, componentwise.
"""
ldivide(F::SphereFunv, G) = _spherefunv_ldivide(F, G)
ldivide(F::SphereFunv, G::SeparableApprox) = _spherefunv_ldivide(F, G)
ldivide(F::_SphvNum, G::SphereFunv) = _spherefunv_ldivide(F, G)

function _spherefunv_mldivide(C, F)
    if _spherefunv_isempty(C) || _spherefunv_isempty(F)
        return spherefunv()
    end
    if !(C isa _SphvNum)
        cheb_error("SPHEREFUN:SPHEREFUNV:mldivide:nonScalar", "Division must be by a scalar.")
    end
    H = _spherefunv_copy(F)
    for j in 1:3
        H.components[j] = mldivide(C, F.components[j])
    end
    return H
end

"""
    mldivide(c, F)  /  c \\ F

Left divide of a SPHEREFUNV by a scalar (port of @spherefunv/mldivide.m).
"""
mldivide(C::SphereFunv, F::_SphvArg) = _spherefunv_mldivide(C, F)
mldivide(C::SphereFunv, F::SeparableApprox) = _spherefunv_mldivide(C, F)
mldivide(C::_SphvNum, F::SphereFunv) = _spherefunv_mldivide(C, F)

function _spherefunv_mrdivide(F, G)
    if _spherefunv_isempty(F) || _spherefunv_isempty(G)
        return spherefunv()
    end
    if !(G isa _SphvNum) && !(G isa ChebFun2)
        cheb_error("SPHEREFUN:SPHEREFUNV:mrdivide:nonScalar", "Division must be scalar valued.")
    end
    H = _spherefunv_copy(F)
    if G isa _SphvNum
        for j in 1:3
            H.components[j] = mrdivide(F.components[j], G)
        end
    else
        for j in 1:3
            H.components[j] = rdivide(F.components[j], G)
        end
    end
    return H
end

"""
    mrdivide(F, g)  /  F / g

Right divide of a SPHEREFUNV by a scalar (port of @spherefunv/mrdivide.m).
"""
mrdivide(F::SphereFunv, G::_SphvArg) = _spherefunv_mrdivide(F, G)
mrdivide(F::SphereFunv, G::SeparableApprox) = _spherefunv_mrdivide(F, G)
mrdivide(F::_SphvNum, G::SphereFunv) = _spherefunv_mrdivide(F, G)

/(F::SphereFunv, G::Union{_SphvArg,SeparableApprox}) = mrdivide(F, G)
/(F::Union{Number,AbstractArray{<:Number}}, G::SphereFunv) = mrdivide(F, G)
\(F::SphereFunv, G::_SphvArg) = mldivide(F, G)
\(F::Union{Number,AbstractArray{<:Number}}, G::SphereFunv) = mldivide(F, G)

# ------------------------------------------------------------------- power ---
function _spherefunv_power(F, G)
    if _spherefunv_isempty(F) || _spherefunv_isempty(G)
        return spherefunv()
    end
    if F isa _SphvNum                       # scalar . ^ SPHEREFUNV
        if length(F) == 1
            scalar = F isa Number ? F : first(F)
            H = _spherefunv_copy(G)
            for jj in 1:3
                H.components[jj] = power(scalar, G.components[jj])
            end
            return H
        else
            cheb_error("SPHEREFUN:SPHEREFUNV:power:double", "Dimension mismatch.")
        end
    elseif G isa _SphvNum                   # SPHEREFUNV . ^ scalar
        if length(G) == 1
            scalar = G isa Number ? G : first(G)
            H = _spherefunv_copy(F)
            for jj in 1:3
                H.components[jj] = power(F.components[jj], scalar)
            end
            return H
        else
            cheb_error("SPHEREFUN:SPHEREFUNV:power:double",
                       "SPHEREFUNV and double size mismatch.")
        end
    elseif F isa SphereFunv && G isa SphereFunv   # SPHEREFUNV.^SPHEREFUNV
        cheb_error("SPHEREFUN:SPHEREFUNV:power:size", "SPHEREFUNV dimension mismatch.")
    else
        cheb_error("SPHEREFUN:SPHEREFUNV:power:inputs", "Unrecognized input arguments.")
    end
end

"""
    power(F, G)  /  F .^ G

Componentwise power of a SPHEREFUNV by a scalar, or of a scalar by a
SPHEREFUNV (port of @spherefunv/power.m).
"""
power(F::SphereFunv, G) = _spherefunv_power(F, G)
power(F::SphereFunv, G::SeparableApprox) = _spherefunv_power(F, G)
power(F::_SphvNum, G::SphereFunv) = _spherefunv_power(F, G)
power(F::SeparableApprox, G::SphereFunv) = _spherefunv_power(F, G)

# ------------------------------------------------------------ vector calculus
"""
    cross(F::SphereFunv, G::SphereFunv)

Cross product of two SPHEREFUNV objects, a SPHEREFUNV (port of
@spherefunv/cross.m).
"""
function cross(F::SphereFunv, G::SphereFunv)
    # Empty check:
    if isempty(F) || isempty(G)
        return spherefunv()
    end
    Fc = F.components
    Gc = G.components
    return vertcat(minus(times(Fc[2], Gc[3]), times(Fc[3], Gc[2])),
                   minus(times(Fc[3], Gc[1]), times(Fc[1], Gc[3])),
                   minus(times(Fc[1], Gc[2]), times(Fc[2], Gc[1])))
end

"""
    dot(F::SphereFunv, G::SphereFunv)

Dot product of two SPHEREFUNV objects: the SPHEREFUN
`F1 .* G1 + F2 .* G2 + F3 .* G3` (port of @spherefunv/dot.m).
"""
function dot(F::SphereFunv, G::SphereFunv)
    # Empty check:
    if isempty(F) || isempty(G)
        return spherefun()
    end
    Fc = F.components
    Gc = G.components
    return plus(plus(times(Fc[1], Gc[1]), times(Fc[2], Gc[2])), times(Fc[3], Gc[3]))
end

"""
    curl(F::SphereFunv)

Curl of a SPHEREFUNV in Cartesian coordinates with tangential derivatives,
a SPHEREFUNV (port of @spherefunv/curl.m).  For a field tangent to the
sphere the result is normal to the sphere.
"""
function curl(F::SphereFunv)
    # Empty check:
    isempty(F) && return spherefunv()
    Fc = F.components
    gx = minus(diff(Fc[3], 2), diff(Fc[2], 3))
    gy = minus(diff(Fc[1], 3), diff(Fc[3], 1))
    gz = minus(diff(Fc[2], 1), diff(Fc[1], 2))
    return spherefunv(gx, gy, gz)
end

"""
    diff(F::SphereFunv, dim = 1, n = 1)

Tangential derivative of each component of a SPHEREFUNV: `dim = 1, 2, 3`
for x, y, z, applied n times (port of @spherefunv/diff.m).  (MATLAB loops
over `F.nComponents`, which is not a SPHEREFUNV property, so that it
errors; the evident intent, the three components, is ported.)
"""
function diff(F::SphereFunv, dim = 1, n = 1)
    # Empty check:
    isempty(F) && return F
    if dim === nothing || (dim isa AbstractArray && isempty(dim))
        dim = 1
    end
    F = _spherefunv_copy(F)
    for j in 1:3
        F.components[j] = diff(F.components[j], dim, n)
    end
    return F
end

"""
    divergence(F::SphereFunv)

Surface divergence of a SPHEREFUNV, `diff(F1, 1) + diff(F2, 2) + diff(F3, 3)`
(a SPHEREFUN) (port of @spherefunv/divergence.m).
"""
function divergence(F::SphereFunv)
    # Empty check:
    isempty(F) && return spherefun()
    Fc = F.components
    return plus(plus(diff(Fc[1], 1), diff(Fc[2], 2)), diff(Fc[3], 3))
end

"""
    div(F::SphereFunv)

Surface divergence of a SPHEREFUNV (port of @spherefunv/div.m), same as
`divergence(F)`.
"""
Base.div(F::SphereFunv) = divergence(F)

"""
    vorticity(F::SphereFunv)

Vorticity of a SPHEREFUNV: `dot(unormal, curl(F))`, a SPHEREFUN (port of
@spherefunv/vorticity.m).
"""
function vorticity(F::SphereFunv)
    isempty(F) && return spherefun()
    Fc = F.components
    dom = Fc[1].domain
    return dot(spherefunv_unormal(dom), curl(F))
end

"""
    vort(F::SphereFunv)

Vorticity of a SPHEREFUNV (port of @spherefunv/vort.m), same as
`vorticity(F)`.
"""
vort(F::SphereFunv) = vorticity(F)

"""
    N = normal(F::SphereFunv)

Projection of the vector field F onto the unit normal of the sphere,
`dot(F, n) .* n` with n = (x, y, z) (port of @spherefunv/normal.m).
"""
function normal(F::SphereFunv)
    if isempty(F)
        return spherefunv()
    end
    Fc = F.components
    dom = Fc[1].domain
    x = spherefun((x, y, z) -> x, dom)
    y = spherefun((x, y, z) -> y, dom)
    z = spherefun((x, y, z) -> z, dom)
    N = spherefunv(x, y, z)
    f = dot(F, N)
    return times(N, f)
end

"""
    T = tangent(F::SphereFunv)

Projection of the vector field F onto the tangent plane of the sphere,
`F - normal(F)` (port of @spherefunv/tangent.m).
"""
function tangent(F::SphereFunv)
    isempty(F) && return F
    return minus(F, normal(F))
end

"""
    v = norm(F::SphereFunv)

Frobenius (L2) norm of a SPHEREFUNV: `sqrt(sum_j norm(F_j)^2)` (port of
@spherefunv/norm.m).  Returns `[]` for an empty SPHEREFUNV.
"""
function norm(F::SphereFunv)
    # Empty check:
    isempty(F) && return Float64[]
    v = 0.0
    for jj in 1:3
        v = v + sum(norm(F.components[jj], 2) .^ 2)
    end
    return sqrt(v)
end

"""
    u, v = helmholtzdecomp(f::SphereFunv)

Helmholtz-Hodge decomposition of a vector field tangent to the sphere,
`f = grad(u) + curl(v)` with SPHEREFUNs u and v of mean zero (port of
@spherefunv/helmholtzdecomp.m).  If f is not tangent to the sphere a
warning is issued and `tangent(f)` is decomposed.  Both potentials are
computed with `spherefun_poisson`.
"""
function helmholtzdecomp(f::SphereFunv)
    # Empty check:
    if isempty(f)
        u = spherefun()
        v = spherefun()
        return u, v
    end

    # Check that f is tangent to the sphere:
    tangentf = tangent(f)
    tol1 = 100 * vscale(f.components[1]) * chebfunpref().cheb2Prefs.chebfun2eps
    tol2 = 100 * vscale(f.components[2]) * chebfunpref().cheb2Prefs.chebfun2eps
    tol3 = 100 * vscale(f.components[3]) * chebfunpref().cheb2Prefs.chebfun2eps
    if norm(minus(f, tangentf)) > tol1 + tol2 + tol3
        cheb_warn("SPHEREFUNV:HELMHOLTZDECOMPOSITON:TANGENT",
                  "The vector field needs to be tangent to the surface of the" *
                  "sphere, taking f = tangent(f).")
    end

    # Compute the "curl-free" component:
    divf = divergence(tangentf)
    m, n = length(divf; nargout = 2)
    u = spherefun_poisson(divf, 0, max(2 * m, 50), max(2 * n, 50))

    # Compute the "divergence-free" component:
    vortf = vort(tangentf)
    m, n = length(vortf; nargout = 2)
    v = spherefun_poisson(vortf, 0, max(2 * m, 50), max(2 * n, 50))
    return u, v
end

"""
    box = minandmax2est(F::SphereFunv, N = 33)

Estimates of the minimum and maximum of each component of a SPHEREFUNV
(port of @spherefunv/minandmax2est.m): `[min1, max1, min2, max2, min3,
max3]`.
"""
function minandmax2est(f::SphereFunv, N = nothing)
    box = Float64[]
    # Check for empty:
    isempty(f) && return box
    if N === nothing || (N isa AbstractArray && isempty(N))
        N = 33
    end
    for jj in 1:3
        box = vcat(box, vec(minandmax2est(f.components[jj], N)))
    end
    return box
end

# ------------------------------------------------------------ evaluation -----
"""
    feval(F::SphereFunv, lambda, theta)  /  F(lambda, theta)
    feval(F::SphereFunv, x, y, z)        /  F(x, y, z)

Evaluate a SPHEREFUNV in spherical or Cartesian coordinates: a `3 x numel(x)`
matrix, one row per component (port of @spherefunv/feval.m).  Returns `[]`
for an empty SPHEREFUNV.
"""
function feval(F::SphereFunv, varargin...)
    # Empty check:
    isempty(F) && return Float64[]
    if length(varargin) < 2
        cheb_error("SPHEREFUN:SPHEREFUNV:feval:numInputs",
                   "Wrong number of evaluation points.")
    end
    rows = [_spherefunv_rowvals(feval(F.components[jj], varargin...)) for jj in 1:3]
    return reduce(vcat, rows)
end
_spherefunv_rowvals(v::Number) = fill(v, 1, 1)
_spherefunv_rowvals(v::AbstractArray) = reshape(collect(v), 1, :)

"""
    get(F::SphereFunv, prop)

GET method for SPHEREFUNV objects (port of @spherefunv/get.m): `prop` is
"components" or "isTransposed".
"""
function get(f::SphereFunv, propName)
    p = String(propName)
    if p == "components"
        return f.components
    elseif p == "isTransposed"
        return f.isTransposed
    else
        cheb_error("SPHEREFUN:SPHEREFUNV:get:propName",
                   "$p is not a valid SPHEREFUNV property.")
    end
end

"""
    isequal(F::SphereFunv, G::SphereFunv)

True if F and G have the same orientation and equal components (there is no
@spherefunv/isequal.m: this is MATLAB's built-in ISEQUAL of objects, which
compares the properties, i.e. `isequal` of each SPHEREFUN component and of
`isTransposed`).
"""
function Base.isequal(F::SphereFunv, G::SphereFunv)
    F.isTransposed == G.isTransposed || return false
    length(F.components) == length(G.components) || return false
    return all(isequal(F.components[j], G.components[j]) for j in eachindex(F.components))
end

"""
    size(F::SphereFunv)          -> (K, M, N)
    size(F::SphereFunv, dim)

Size of a SPHEREFUNV (port of @spherefunv/size.m): `(3, Inf, Inf)` for a
column SPHEREFUNV and `(Inf, Inf, 3)` for a row one.  `()` for an empty
SPHEREFUNV (`[]` with a dimension).
"""
function size(F::SphereFunv)
    isempty(F) && return ()
    return _spherefunv_size(F)
end
function size(F::SphereFunv, dim::Integer)
    isempty(F) && return Float64[]
    K, M, N = _spherefunv_size(F)
    if dim == 1
        return K
    elseif dim == 2
        return M
    elseif dim == 3
        return N
    else
        cheb_error("SPHEREFUN:SPHEREFUNV:size:dim", "Unrecognised dimension.")
    end
end
function _spherefunv_size(F::SphereFunv)
    nF = 3.0
    if !F.isTransposed
        return (nF, Inf, Inf)
    else
        return (Inf, Inf, nF)
    end
end

"""
    F(k)              (k = 1, 2, 3: the k-th component, a SPHEREFUN)
    F(lambda, theta)  (evaluation in spherical coordinates, see `feval`)
    F(x, y, z)        (evaluation in Cartesian coordinates)

Port of @spherefunv/subsref.m ("()" indexing; `F[k]` is the same as
`F(k)`).  `F.components` etc. are the fields; `get(F, prop)` the "." case.
"""
function (F::SphereFunv)(varargin...)
    # Empty check:
    isempty(F) && return Float64[]
    if length(varargin) == 2         # spherical coordinates
        lam = varargin[1]
        th = varargin[2]
        return feval(F, lam, th)
    elseif length(varargin) == 3     # Cartesian coordinates
        x = varargin[1]
        y = varargin[2]
        z = varargin[3]
        return feval(F, x, y, z)
    elseif length(varargin) >= 1 && varargin[1] isa _SphvNum
        k = varargin[1]
        if all(k .== 1)
            return F.components[1]
        elseif all(k .== 2)
            return F.components[2]
        elseif all(k .== 3)
            return F.components[3]
        else
            cheb_error("SPHEREFUN:SPHEREFUNV:subsref:index",
                       "SPHEREFUNV only contains three components.")
        end
    else
        cheb_error("SPHEREFUN:SPHEREFUNV:subsref:unexpectedType", "Unexpected index.")
    end
end

getindex(F::SphereFunv, varargin...) = F(varargin...)

"""
    subsref(F::SphereFunv, "()", args...), subsref(F, ".", prop)

Port of @spherefunv/subsref.m in function form.
"""
function subsref(F::SphereFunv, typ::AbstractString, subs...)
    isempty(F) && return Float64[]
    if typ == "()"
        return F(subs...)
    elseif typ == "."
        return get(F, subs[1])
    else
        cheb_error("SPHEREFUN:SPHEREFUNV:subsref:unexpectedType",
                   "??? Unexpected index.type of $typ")
    end
end

# ----------------------------------------------------------- concatenation ---
function _spherefunv_horzcat(varargin...)
    cheb_error("SPHEREFUN:SPHEREFUNV:horzcat:notSupported",
               "Horizontal concatenation of SPHEREFUNV objects is not supported.")
end

"""
    horzcat(F::SphereFunv, ...)  /  [F G]

Horizontal concatenation of SPHEREFUNV objects is not supported (port of
@spherefunv/horzcat.m).
"""
horzcat(F::SphereFunv, varargin...) = _spherefunv_horzcat(F, varargin...)
Base.hcat(F::SphereFunv, varargin...) = _spherefunv_horzcat(F, varargin...)

function _spherefunv_vertcat(F, G)
    # Empty check:
    if _spherefunv_isempty(F) || _spherefunv_isempty(G)
        return spherefunv()
    end
    if G isa Number
        Fc = F.components
        dom = Fc[1].domain
        G = spherefun(G, Fc[1].domain)
    elseif F isa Number
        Gc = G.components
        dom = Gc[1].domain
        F = spherefun(F, Gc[1].domain)
    elseif G isa SphereFun
        if !domainCheck(F.components[1], G)
            cheb_error("SPHEREFUN:SPHEREFUNV:vertcat:domain", "Inconsistent domains.")
        end
        dom = G.domain
    else
        cheb_error("SPHEREFUN:SPHEREFUNV:vertcat:notSupported",
                   "Vertical concatenation of these objects is not supported.")
    end
    if F isa SphereFunv
        op = Any[F.components..., G]
    else
        op = Any[F, G.components...]
    end
    # (As in MATLAB the domain, a row vector, becomes an extra argument of the
    # constructor, so that this always errors: a SPHEREFUNV has exactly
    # three components.)
    return spherefunv(op, reshape(collect(dom), 1, :))
end

"""
    vertcat(F::SphereFunv, g)  /  [F; g]

Vertical concatenation of a SPHEREFUNV and a SPHEREFUN or a number (port of
@spherefunv/vertcat.m).  Since a SPHEREFUNV always has three components,
this throws, as in MATLAB.
"""
vertcat(F::SphereFunv, G) = _spherefunv_vertcat(F, G)
vertcat(F::Number, G::SphereFunv) = _spherefunv_vertcat(F, G)
Base.vcat(F::SphereFunv, G::Union{Number,SeparableApprox,SphereFunv}) = vertcat(F, G)
Base.vcat(F::Number, G::SphereFunv) = vertcat(F, G)

# ----------------------------------------------------------------- display ---
"""
    show(io, F::SphereFunv), disp(F::SphereFunv)

Display a SPHEREFUNV (port of @spherefunv/disp.m and display.m).
"""
function Base.show(io::IO, ::MIME"text/plain", F::SphereFunv)
    if isempty(F)
        print(io, "empty spherefunv")
        return
    end
    tString = F.isTransposed ? "Row vector" : "Column vector"
    println(io, "   spherefunv object (", tString, ") containing")
    for j in 1:3
        show(io, MIME("text/plain"), F.components[j])
        j < 3 && println(io)
    end
end
Base.show(io::IO, F::SphereFunv) =
    print(io, isempty(F) ? "empty spherefunv" :
          "spherefunv (" * (F.isTransposed ? "row" : "column") * " vector)")
disp(F::SphereFunv) = show(stdout, MIME("text/plain"), F)

# ---------------------------------------------------------- plotting data ----
# The graphical methods quiver and quiver3: these functions return the data
# that MATLAB would plot (an MStruct) instead of drawing (cf. quiverData for
# CHEBFUN2V objects).

"""
    data = quiverData(F::SphereFunv)
    data = quiver3Data(F::SphereFunv)

Data of QUIVER(F) / QUIVER3(F) for a SPHEREFUNV (port of the data part of
@spherefunv/quiver.m and quiver3.m): the arrows are at the 2562 icosahedral
nodes (4 levels of bisection of the icosahedron, `getIcosNodes(4, 0)`).  An
MStruct with fields `x`, `y`, `z` (the nodes), `u`, `v`, `w` (the components
of F there), `color` ("k") and the background sphere that MATLAB draws when
the plot is not held: `sphereX`, `sphereY`, `sphereZ` (0.99 times the unit
sphere on a 102 x 102 longitude/latitude grid, MATLAB's `sphere(101)`) and
`sphereColor`.  An empty F gives an empty MStruct.
"""
function quiverData(F::SphereFunv)
    # Empty check:
    isempty(F) && return MStruct()

    # Generate a unit sphere (plotted slightly smaller than the unit sphere).
    XX, YY, ZZ = _spherefunv_sphere(101)
    clr = [255, 255, 204] ./ 255
    scl = 0.99

    # Plot vectors at the Icosahedral nodes, which are well separated and
    # make the vector field stand out much better.
    x, _ = _spherefunv_getIcosNodes(4, 0)

    # Evaluate the components of the field.
    fxv = feval(F.components[1], x[:, 1], x[:, 2], x[:, 3])
    fyv = feval(F.components[2], x[:, 1], x[:, 2], x[:, 3])
    fzv = feval(F.components[3], x[:, 1], x[:, 2], x[:, 3])

    return MStruct(x = x[:, 1], y = x[:, 2], z = x[:, 3], u = fxv, v = fyv, w = fzv,
                   color = "k", sphereX = scl .* XX, sphereY = scl .* YY,
                   sphereZ = scl .* ZZ, sphereColor = clr)
end
quiver3Data(F::SphereFunv) = quiverData(F)

# MATLAB's built-in SPHERE(n) (clean-room, from its documented behaviour): the
# (n+1) x (n+1) coordinate matrices of the unit sphere on a grid of n+1
# equally spaced azimuths in [-pi, pi] (columns) and elevations in
# [-pi/2, pi/2] (rows).
function _spherefunv_sphere(n::Integer)
    theta = [-pi + 2 * pi * j / n for j in 0:n]
    phi = [-pi / 2 + pi * i / n for i in 0:n]
    X = cos.(phi) * transpose(cos.(theta))
    Y = cos.(phi) * transpose(sin.(theta))
    Z = sin.(phi) * ones(1, n + 1)
    return X, Y, Z
end

# MATLAB [C, ~, ic] = unique(A, 'rows'): the sorted unique rows of A and the
# index of each row of A in C.
function _spherefunv_uniquerows(A::AbstractMatrix)
    nr = size(A, 1)
    p = sortperm(1:nr; lt = (i, j) -> isless(view(A, i, :), view(A, j, :)))
    C = similar(A, 0, size(A, 2))
    ic = zeros(Int, nr)
    keep = Int[]
    for (k, i) in enumerate(p)
        if k == 1 || view(A, i, :) != view(A, p[k-1], :)
            push!(keep, i)
        end
        ic[i] = length(keep)
    end
    return A[keep, :], ic
end

# Normalize the rows of x (project the nodes to the sphere), as MATLAB's
# bsxfun(@rdivide, x, sqrt(sum(x.^2, 2))).
function _spherefunv_rownormalize(x::AbstractMatrix)
    x_l2 = [sqrt(x[i, 1]^2 + x[i, 2]^2 + x[i, 3]^2) for i in 1:size(x, 1)]
    return x ./ x_l2
end

# The triangular faces of the convex hull of points on the unit sphere,
# oriented counterclockwise seen from outside (the role of MATLAB's
# `freeBoundary(triangulation(delaunay(x), x))`; clean-room).  Brute force:
# a triple of points is a face if all other points lie on the inner side of
# its plane.  (Fine for the small node sets used here; points in degenerate
# position, four on a face plane, are not handled.)
function _spherefunv_hullfaces(x::AbstractMatrix)
    N = size(x, 1)
    tri = Vector{Int}[]
    tol = 1e-12
    for i in 1:N-2, j in i+1:N-1, k in j+1:N
        a = x[i, :]
        nrm = LinearAlgebra.cross(x[j, :] - a, x[k, :] - a)
        s = [LinearAlgebra.dot(x[l, :] - a, nrm) for l in 1:N]
        if all(<=(tol), s)
            push!(tri, LinearAlgebra.dot(nrm, a) > 0 ? [i, j, k] : [i, k, j])
        elseif all(>=(-tol), s)
            push!(tri, LinearAlgebra.dot(nrm, a) > 0 ? [i, k, j] : [i, j, k])
        end
    end
    return permutedims(reduce(hcat, tri))
end

# The 20 faces of the icosahedron with vertices x (the triples of vertices at
# mutual edge distance), oriented counterclockwise seen from outside.  (MATLAB
# gets them from delaunay/freeBoundary; the face order may differ, which does
# not change the refined node sets: each refinement sorts its new nodes.)
function _spherefunv_icosfaces(x::AbstractMatrix)
    N = size(x, 1)
    d = [LinearAlgebra.norm(x[i, :] - x[j, :]) for i in 1:N, j in 1:N]
    edge = minimum(d[i, j] for i in 1:N, j in 1:N if i != j)
    isedge(i, j) = abs(d[i, j] - edge) <= 1e-8 * edge
    tri = Vector{Int}[]
    for i in 1:N-2, j in i+1:N-1, k in j+1:N
        if isedge(i, j) && isedge(j, k) && isedge(i, k)
            nrm = LinearAlgebra.cross(x[j, :] - x[i, :], x[k, :] - x[i, :])
            push!(tri, LinearAlgebra.dot(nrm, x[i, :]) > 0 ? [i, j, k] : [i, k, j])
        end
    end
    return permutedims(reduce(hcat, tri))
end

"""
    x, tri = _spherefunv_getIcosNodes(k, type)

Icosahedral node sets on the unit sphere (port of the local function
getIcosNodes of @spherefunv/quiver.m, by Grady Wright).  `type = 0`: k
levels of bisection of the 20 spherical triangles of the icosahedron,
`N = 10*4^k + 2` nodes.  `type = 1`: the first level trisects the edges,
`N = 10*3^2*4^k + 2` nodes.  `tri` is a triangulation of the nodes.

The node order is that of MATLAB (the 12 icosahedron vertices, then at
each level the new nodes in sorted order); the triangle order may differ.
(The type 1 branch fails in MATLAB, which calls a nonexistent
`triangulate`; the evident intent, the triangulation of the new nodes, is
ported.)
"""
function _spherefunv_getIcosNodes(k::Integer, type::Integer)
    # Here are the nodes for the base icosahedron
    p = (1 + sqrt(5)) / 2
    x = [0.0 p 1; 0 -p 1; 0 p -1; 0 -p -1; 1 0 p; -1 0 p;
         1 0 -p; -1 0 -p; p 1 0; -p 1 0; p -1 0; -p -1 0]

    # Scale nodes so that they are on the surface of the sphere.
    x = _spherefunv_rownormalize(x)

    # Triangulate the points
    tri = _spherefunv_icosfaces(x)

    if type == 0 && k == 0
        return x, tri
    end

    if type == 1
        x, tri = _spherefunv_trisectTri(x, tri)
        if k == 0
            return x, tri
        end
    end

    # Now just bisect the triangles.
    for i in 1:k
        x, tri = _spherefunv_bisectTri(x, tri)
    end
    return x, tri
end

# Subdivide a triangular mesh using triangular trisection (port of the local
# function trisectTri of @spherefunv/quiver.m).
function _spherefunv_trisectTri(x, tri)
    nt = size(tri, 1)
    v1 = zeros(2 * nt, 3)
    v2 = zeros(2 * nt, 3)
    v3 = zeros(2 * nt, 3)
    k = 1
    for j in 1:nt
        v1[k:k+1, :] = _spherefunv_trisectEdge(x[tri[j, 1], :], x[tri[j, 2], :])
        v2[k:k+1, :] = _spherefunv_trisectEdge(x[tri[j, 2], :], x[tri[j, 3], :])
        v3[k:k+1, :] = _spherefunv_trisectEdge(x[tri[j, 3], :], x[tri[j, 1], :])
        k = k + 2
    end
    v = [v1; v2; v3]

    # Add the circumcenter of the original triangle to the list.
    v = [v; _spherefunv_circumcenterSphTri(tri, x)]
    v = [x; v]

    # Remove repeating vertices.
    x, _ = _spherefunv_uniquerows(v)

    # Project the nodes to the sphere.
    x = _spherefunv_rownormalize(x)

    # Triangulate the new nodes.
    tri = _spherefunv_hullfaces(x)
    return x, tri
end

# Subdivide a triangular mesh using triangular bisection (port of the local
# function bisectTri of @spherefunv/quiver.m).
function _spherefunv_bisectTri(x, tri)
    # Number of vertices:
    Nx = size(x, 1)

    # Number of triangles:
    Nt = size(tri, 1)

    # Bisect each edge:
    v1 = (x[tri[:, 1], :] + x[tri[:, 2], :]) / 2
    v2 = (x[tri[:, 2], :] + x[tri[:, 3], :]) / 2
    v3 = (x[tri[:, 3], :] + x[tri[:, 1], :]) / 2
    v = [v1; v2; v3]

    # Remove repeating vertices:
    v, idx = _spherefunv_uniquerows(v)

    # Assign indices to the new triangle vertices:
    v1 = Nx .+ idx[1:Nt]
    v2 = Nx .+ idx[(Nt+1):2*Nt]
    v3 = Nx .+ idx[(2*Nt+1):3*Nt]

    # Define new triangles:
    t1 = [tri[:, 1] v1 v3]
    t2 = [tri[:, 2] v2 v1]
    t3 = [tri[:, 3] v3 v2]
    t4 = [v1 v2 v3]

    # New vertices and triangles:
    x = [x; v]
    x = _spherefunv_rownormalize(x)  # Project the nodes to the sphere.
    tri = [t1; t2; t3; t4]
    return x, tri
end

# Trisect the great circle arc joining two points on the sphere (port of the
# local function trisectEdge of @spherefunv/quiver.m): a 2 x 3 matrix, the
# points at 1/3 and 2/3 of the distance from x1 to x2.
function _spherefunv_trisectEdge(x1, x2)
    dp = LinearAlgebra.dot(x1, x2)
    alp = 1 / 3 * macos(dp)
    denom = dp^2 - 1
    c1 = (dp * cos(2 * alp) - cos(alp)) / denom
    c2 = (dp * cos(alp) - cos(2 * alp)) / denom
    return [transpose(x1 * c1 + x2 * c2); transpose(x2 * c1 + x1 * c2)]
end

# Circumcenters of the spherical triangles tri with vertices nodes,
# projected to the sphere (port of the local function circumcenterSphTri of
# @spherefunv/quiver.m).
function _spherefunv_circumcenterSphTri(tri, nodes)
    x = nodes[:, 1]
    y = nodes[:, 2]
    z = nodes[:, 3]
    t1 = tri[:, 1]
    t2 = tri[:, 2]
    t3 = tri[:, 3]

    # For each point, compute the distances between each of the vertices.
    rd2_1 = 2 .* (1 .- (x[t1] .* x[t2] .+ y[t1] .* y[t2] .+ z[t1] .* z[t2]))
    rd2_2 = 2 .* (1 .- (x[t2] .* x[t3] .+ y[t2] .* y[t3] .+ z[t2] .* z[t3]))
    rd2_3 = 2 .* (1 .- (x[t1] .* x[t3] .+ y[t1] .* y[t3] .+ z[t1] .* z[t3]))

    rowdot(A, B) = vec(sum(A .* B; dims = 2))
    rowcross(A, B) = hcat(A[:, 2] .* B[:, 3] .- A[:, 3] .* B[:, 2],
                          A[:, 3] .* B[:, 1] .- A[:, 1] .* B[:, 3],
                          A[:, 1] .* B[:, 2] .- A[:, 2] .* B[:, 1])
    N1 = nodes[t1, :]
    N2 = nodes[t2, :]
    N3 = nodes[t3, :]

    alpha = rd2_2 .* rowdot(N1 - N2, N1 - N3)
    denom = 2 .* vec(sum(rowcross(N1 - N2, N2 - N3) .^ 2; dims = 2))
    alpha = alpha ./ denom

    beta = rd2_3 .* rowdot(N2 - N1, N2 - N3)
    beta = beta ./ denom

    gamma = rd2_1 .* rowdot(N3 - N1, N3 - N2)
    gamma = gamma ./ denom

    xc = alpha .* N1 .+ beta .* N2 .+ gamma .* N3

    # Project onto the sphere.
    return _spherefunv_rownormalize(xc)
end

# ------------------------------------------------------------------ exports --
export vorticity, vort, tangent, helmholtzdecomp, spherefunv_unormal,
    spherefunv_coeffs2spherefunv, spherefunv_coeffs2vals, spherefunv_vals2coeffs
