# Ports of the methods of @chebfun2v (except the constructor chebfun2v.m,
# isempty.m, disp.m and display.m, which are in chebfun2v.jl, and roots.m,
# which is in chebfun2v_roots.jl).

export curl, divergence, divgrad, cross, dot, normal, quiverData, quiver3Data,
    chebfun2v_coeffs2vals, chebfun2v_vals2coeffs, chebfun2v_coeffs2chebfun2v

# Numeric arguments (MATLAB doubles).
const _C2vNum = Union{Number,AbstractArray{<:Number}}
# Arguments of the Julia operators with a CHEBFUN2V.
const _C2vArg = Union{Number,AbstractArray{<:Number},SeparableApprox,ChebFun2v}

_c2v_isempty(x) = x === nothing || (x isa AbstractArray && isempty(x)) ||
    (x isa Union{SeparableApprox,ChebFun2v} && isempty(x))

# MATLAB uminus of a number, an array or an object.
_c2v_uminus(g::_C2vNum) = -g
_c2v_uminus(g) = uminus(g)

# MATLAB x.' of a number or an array (a Julia Vector is a column).
_c2v_mtranspose(x::Number) = x
_c2v_mtranspose(x::AbstractVector) = reshape(collect(x), 1, :)
_c2v_mtranspose(x::AbstractMatrix) = permutedims(x)
_c2v_mtranspose(x) = transpose(x)

# A copy of a CHEBFUN2V with its own vector of components (value
# semantics: assigning F.components[j] must not change the argument).
_c2v_copy(F::ChebFun2v) = ChebFun2v(copy(F.components), F.nComponents, F.isTransposed)

# A copy of F with the components replaced (value semantics).
function _c2v_setcomponents(F::ChebFun2v, comps)
    F = _c2v_copy(F)
    F.components = collect(Any, comps)
    return F
end

# ------------------------------------------------------------------ vscale ---
"""
    vscale(F::ChebFun2v)

Vertical scale of a CHEBFUN2V: the largest vertical scale of its components
(port of @chebfun2v/vscale.m).
"""
function vscale(F::ChebFun2v)
    vscl = [vscale(F.components[jj]) for jj in 1:F.nComponents]
    return maximum(vscl)
end

# ---------------------------------------------------------- coefficients -----
"""
    X, Y = coeffs2(F::ChebFun2v)
    X, Y = coeffs2(F::ChebFun2v, m, n)

Bivariate Chebyshev coefficients of the first two components of a CHEBFUN2V
(port of @chebfun2v/coeffs2.m).  Returns `()` for an empty CHEBFUN2V.
"""
function coeffs2(f::ChebFun2v, varargin...)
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
    X, Y = chebfun2v_coeffs2vals(U, V)

Convert two matrices of bivariate Chebyshev coefficients to values on a
tensor Chebyshev grid (port of the static method chebfun2v.coeffs2vals).
"""
function chebfun2v_coeffs2vals(U, V)
    X = chebfun2_coeffs2vals(U)
    Y = chebfun2_coeffs2vals(V)
    return X, Y
end

"""
    U, V = chebfun2v_vals2coeffs(X, Y)

Convert two matrices of values on a tensor Chebyshev grid to bivariate
Chebyshev coefficients (port of the static method chebfun2v.vals2coeffs).
"""
function chebfun2v_vals2coeffs(X, Y)
    U = chebfun2_vals2coeffs(X)
    V = chebfun2_vals2coeffs(Y)
    return U, V
end

"""
    F = chebfun2v_coeffs2chebfun2v(X, Y)

The CHEBFUN2V whose components have the bivariate Chebyshev coefficients X
and Y (port of the static method chebfun2v.coeffs2chebfun2v).
"""
function chebfun2v_coeffs2chebfun2v(X, Y)
    U = chebfun2(X, "coeffs")
    V = chebfun2(Y, "coeffs")
    return chebfun2v(U, V)
end

# ----------------------------------------------------------------- compose ---
# Types of other components that may not be ported yet.
_c2v_isa(x, name::Symbol) = isdefined(@__MODULE__, name) && x isa getfield(@__MODULE__, name)

"""
    compose(F::ChebFun2v, op)

Composition of a CHEBFUN2V with a CHEBFUN2 or CHEBFUN2V `op` (port of
@chebfun2v/compose.m): for F = [f; g], `op(f, g)` (a CHEBFUN2), or for a
CHEBFUN2V op the CHEBFUN2V of the compositions with its components.  A
CHEBFUN2V with three components can be composed with a CHEBFUN3 or
CHEBFUN3V.  F must be real and its image contained in the domain of op.
"""
function compose(f::ChebFun2v, op)
    # Empty check:
    if isempty(f) || _c2v_isempty(op)
        if op isa ChebFun2v || _c2v_isa(op, :ChebFun3v)
            return chebfun2v()
        else
            return chebfun2()
        end
    end

    # Interpret F as a complex-valued function:
    if f.nComponents == 1 && (op isa ChebFun2 || op isa ChebFun2v)
        F = vertcat(real(f), imag(f))
        return compose(F, op)
    end

    # Check that F is real-valued:
    if !isreal(f)
        cheb_error("CHEBFUN:CHEBFUN2V:COMPOSE:Complex",
                   "The first CHEBFUN2V object must be real-valued.")
    end

    if f.nComponents == 1
        # Call compose for a CHEBFUN2:
        return compose(f.components[1], op)

    elseif f.nComponents == 2
        if op isa ChebFun2
            # Extract the components:
            f1 = f.components[1]
            f2 = f.components[2]
            # Check that image(f) is contained in domain(op).
            rangef = minandmax2est(f)          # Estimate of image(f).
            tol = 100 * chebfun2eps() * max(vscale(f), vscale(op)) *
                  norm(f1.domain, Inf)         # Tolerance.
            if !isSubset(rangef, op.domain, tol)
                cheb_error("CHEBFUN:CHEBFUN2V:COMPOSE:DomainMismatch2",
                           "OP(F) is not defined, since image(F) is not contained in domain(OP).")
            end
            # Call constructor:
            pref = chebfunpref()
            if isPeriodicTech(f)
                pref.tech = get(f1.rows[:, 1].funs[1], "tech")
            end
            return chebfun2(VecOp((x, y) -> feval(op, feval(f1, x, y), feval(f2, x, y))),
                            f1.domain, pref)
        elseif op isa ChebFun2v
            # Call compose for each component:
            F = compose(f, op.components[1])
            for jj in 2:op.nComponents
                F = vertcat(F, compose(f, op.components[jj]))
            end
            return F
        else
            cheb_error("CHEBFUN:CHEBFUN2V:COMPOSE:OP2", "OP not recognized.")
        end

    elseif f.nComponents == 3
        if _c2v_isa(op, :ChebFun3)
            # Extract the components:
            f1 = f.components[1]
            f2 = f.components[2]
            f3 = f.components[3]
            # Check that image(f) is contained in domain(op).
            rangef = minandmax2est(f)          # Estimate of image(f).
            tol = 100 * chebfun2eps() * max(vscale(f), vscale(op)) *
                  norm(f1.domain, Inf)         # Tolerance.
            if !isSubset(rangef, op.domain, tol)
                cheb_error("CHEBFUN:CHEBFUN2V:COMPOSE:DomainMismatch3",
                           "OP(F) is not defined, since image(F) is not contained in domain(OP).")
            end
            # Call constructor:
            pref = chebfunpref()
            if isPeriodicTech(f)
                pref.tech = get(f1.rows[:, 1].funs[1], "tech")
            end
            return chebfun2(VecOp((x, y) -> feval(op, feval(f1, x, y), feval(f2, x, y),
                                                  feval(f3, x, y))),
                            f1.domain, pref)
        elseif _c2v_isa(op, :ChebFun3v)
            # Call compose for each component:
            F = compose(f, op.components[1])
            for jj in 2:op.nComponents
                F = vertcat(F, compose(f, op.components[jj]))
            end
            return F
        else
            cheb_error("CHEBFUN:CHEBFUN2V:COMPOSE:OP3", "OP not recognized.")
        end
    end
end

# ------------------------------------------------------ real, imag, conj -----
"""
    conj(F::ChebFun2v)

Complex conjugate of each component of a CHEBFUN2V (port of
@chebfun2v/conj.m).
"""
function conj(F::ChebFun2v)
    isempty(F) && return F
    return _c2v_setcomponents(F, [conj(c) for c in F.components])
end

"""
    real(F::ChebFun2v)

Real part of each component of a CHEBFUN2V (port of @chebfun2v/real.m).
"""
function real(F::ChebFun2v)
    isempty(F) && return F
    return _c2v_setcomponents(F, [real(c) for c in F.components])
end

"""
    imag(F::ChebFun2v)

Imaginary part of each component of a CHEBFUN2V (port of
@chebfun2v/imag.m).
"""
function imag(F::ChebFun2v)
    isempty(F) && return F
    return _c2v_setcomponents(F, [imag(c) for c in F.components])
end

"""
    isreal(F::ChebFun2v)

True if all the components of the CHEBFUN2V are real (port of
@chebfun2v/isreal.m).  An empty CHEBFUN2V is real.
"""
function isreal(f::ChebFun2v)
    isempty(f) && return true
    return all(isreal(f.components[ii]) for ii in 1:f.nComponents)
end

"""
    isPeriodicTech(F::ChebFun2v)

True if all the components of F are built on a periodic technology (port of
@chebfun2v/isPeriodicTech.m).
"""
isPeriodicTech(f::ChebFun2v) = all(isPeriodicTech(f.components[j]) for j in 1:f.nComponents)

# ---------------------------------------------------- transpose, uminus ------
"""
    transpose(F::ChebFun2v)

Swap a column CHEBFUN2V to a row CHEBFUN2V and vice versa (port of
@chebfun2v/transpose.m).
"""
function transpose(F::ChebFun2v)
    F = _c2v_copy(F)
    F.isTransposed = !F.isTransposed
    return F
end

"""
    ctranspose(F::ChebFun2v)  /  F'

Conjugate transpose of a CHEBFUN2V (port of @chebfun2v/ctranspose.m).
"""
function ctranspose(F::ChebFun2v)
    F = transpose(F)
    return conj(F)
end
adjoint(F::ChebFun2v) = ctranspose(F)

"""
    uminus(F::ChebFun2v)  /  -F

Negate each component of a CHEBFUN2V (port of @chebfun2v/uminus.m).
"""
function uminus(F::ChebFun2v)
    isempty(F) && return F
    return _c2v_setcomponents(F, [uminus(c) for c in F.components])
end

"""uplus(F::ChebFun2v): unary plus (port of @chebfun2v/uplus.m)."""
uplus(F::ChebFun2v) = F

# -------------------------------------------------------------------- plus ---
"""
    plus(F, G)  /  F + G

Plus for CHEBFUN2V objects (port of @chebfun2v/plus.m).  G may be a
CHEBFUN2V with the same number of components and orientation, a CHEBFUN2
(added to each component), a scalar, or a vector with one entry per
component.
"""
function plus(F::ChebFun2v, G)
    # Empty check:
    if isempty(F) || _c2v_isempty(G)
        return chebfun2v()
    end
    nF = F.nComponents
    F = _c2v_copy(F)
    if G isa _C2vNum                        # CHEBFUN2V + DOUBLE
        if length(G) == 1                   # CHEBFUN2V + SCALAR
            g = G isa Number ? G : first(G)
            for jj in 1:nF
                F.components[jj] = plus(F.components[jj], g)
            end
        elseif length(G) == nF              # CHEBFUN2V + MATRIX
            for jj in 1:nF
                F.components[jj] = plus(F.components[jj], G[jj])
            end
        else
            cheb_error("CHEBFUN:CHEBFUN2V:plus:doubleSize", "Dimension mismatch.")
        end
    elseif G isa ChebFun2                   # CHEBFUN2V + CHEBFUN2
        for jj in 1:nF
            F.components[jj] = plus(F.components[jj], G)
        end
    elseif G isa ChebFun2v                  # CHEBFUN2V + CHEBFUN2V
        nG = G.nComponents
        if nG != nF
            cheb_error("CHEBFUN:CHEBFUN2V:plus:components",
                       "The chebfun2v objects do not have the same components.")
        end
        if G.isTransposed != F.isTransposed
            cheb_error("CHEBFUN:CHEBFUN2V:plus:transposed", "Dimension mismatch.")
        end
        for jj in 1:nF                      # Add each component together
            F.components[jj] = plus(F.components[jj], G.components[jj])
        end
    else
        cheb_error("CHEBFUN:CHEBFUN2V:plus:type", "Unrecongized input arguments")
    end
    return F
end
plus(F::ChebFun2v, G::SeparableApprox) = invoke(plus, Tuple{ChebFun2v,Any}, F, G)
plus(F::_C2vNum, G::ChebFun2v) = plus(G, F)

"""
    minus(F, G)  /  F - G

Minus for CHEBFUN2V objects (port of @chebfun2v/minus.m): `plus(F, -G)`.
"""
minus(f::ChebFun2v, g) = plus(f, _c2v_uminus(g))
minus(f::ChebFun2v, g::SeparableApprox) = plus(f, uminus(g))
minus(f::_C2vNum, g::ChebFun2v) = plus(f, uminus(g))

+(F::ChebFun2v, G::_C2vArg) = plus(F, G)
+(F::Union{Number,AbstractArray{<:Number},SeparableApprox}, G::ChebFun2v) = plus(F, G)
+(F::ChebFun2v) = uplus(F)
-(F::ChebFun2v, G::_C2vArg) = minus(F, G)
-(F::Union{Number,AbstractArray{<:Number},SeparableApprox}, G::ChebFun2v) = minus(F, G)
-(F::ChebFun2v) = uminus(F)

# ------------------------------------------------------------------- times ---
"""
    times(F, G)  /  F .* G

Pointwise multiplication for CHEBFUN2V objects (port of
@chebfun2v/times.m): componentwise with a CHEBFUN2V, with a CHEBFUN2 or a
scalar each component, or with a vector one entry per component.
"""
function times(F::ChebFun2v, G)
    # Empty check:
    if isempty(F) || _c2v_isempty(G)
        return chebfun2v()
    end
    nF = F.nComponents
    F = _c2v_copy(F)
    if G isa _C2vNum                        # CHEBFUN2V.*double
        if length(G) == 1                   # CHEBFUN2V.*scalar
            scalar = G isa Number ? G : first(G)
            for jj in 1:nF
                F.components[jj] = times(F.components[jj], scalar)
            end
        elseif size(G, 1) == nF || (F.isTransposed && size(G, 2) == nF)
            for jj in 1:nF
                F.components[jj] = times(F.components[jj], G[jj])
            end
        else
            cheb_error("CHEBFUN:CHEBFUN2V:times:double",
                       "CHEBFUN2V and double size mismatch.")
        end
    elseif G isa ChebFun2v                  # CHEBFUN2V . * CHEBFUN2V
        nG = G.nComponents
        if nF != nG
            cheb_error("CHEBFUN:CHEBFUN2V:times:times", "CHEBFUN2V components mismatch.")
        end
        for jj in 1:nF
            F.components[jj] = times(F.components[jj], G.components[jj])
        end
    elseif G isa ChebFun2                   # CHEBFUN2 * CHEBFUN2V
        for jj in 1:nF
            F.components[jj] = times(F.components[jj], G)
        end
    else
        cheb_error("CHEBFUN:CHEBFUN2V:times:inputs", "Unrecognized input arguments.")
    end
    return F
end
times(F::ChebFun2v, G::SeparableApprox) = invoke(times, Tuple{ChebFun2v,Any}, F, G)
times(F::_C2vNum, G::ChebFun2v) = times(G, F)

# ------------------------------------------------------------------ mtimes ---
"""
    mtimes(F, G)  /  F * G

Matrix multiplication for CHEBFUN2V objects (port of @chebfun2v/mtimes.m):
scalar * CHEBFUN2V, a matrix with `nComponents` columns times a column
CHEBFUN2V (a CHEBFUN2 for a row vector, a CHEBFUN2V otherwise), a row
CHEBFUN2V times a column CHEBFUN2V (the dot product), and CHEBFUN2V *
CHEBFUN2 (componentwise product).
"""
function _c2v_mtimes(F, G)
    # This is the MATLAB method chebfun2v/mtimes; one of F, G is a CHEBFUN2V.
    if _c2v_isempty(F) || _c2v_isempty(G)
        return chebfun2v()
    end

    # If the CHEBFUN2V object is transposed, then compute (G.'*f.').'
    if F isa ChebFun2v && !(G isa ChebFun2v)
        if F.isTransposed
            return mtimes(_c2v_mtranspose(G), transpose(F))
        end
    end

    if G isa ChebFun2v && !(F isa ChebFun2v)
        if G.isTransposed
            return transpose(mtimes(transpose(G), _c2v_mtranspose(F)))
        end
    end

    if F isa _C2vNum                        # doubles * CHEBFUN2V
        if length(F) == 1                   # scalar * CHEBFUN2V
            cnst = F isa Number ? F : first(F)
            F = _c2v_copy(G)
            for j in 1:F.nComponents
                F.components[j] = mtimes(cnst, F.components[j])
            end
            return F
        elseif size(F, 2) == G.nComponents  # matrix * column CHEBFUN2V
            vec_ = F isa AbstractVector ? reshape(F, :, 1) : F
            nG = G.nComponents
            if size(vec_, 1) == 1
                F = mtimes(vec_[1, 1], G.components[1])
                for jj in 2:nG
                    F = plus(F, mtimes(vec_[1, jj], G.components[jj]))
                end
                return F
            else
                store = Any[]
                for jj in 1:size(vec_, 1)
                    push!(store, mtimes(vec_[jj:jj, :], G))
                end
                return chebfun2v(store)
            end
        else
            cheb_error("CHEBFUN:CHEBFUN2V:mtimes:double1", "Dimension mismatch.")
        end
    elseif G isa _C2vNum                    # CHEBFUN2V * double
        if length(G) == 1                   # CHEBFUN2V * scalar
            return mtimes(G, F)
        else
            cheb_error("CHEBFUN:CHEBFUN2V:mtimes:double2",
                       "CHEBFUN2V and double size mismatch.")
        end
    elseif F isa ChebFun2v && G isa ChebFun2v   # dot product if dimensions are right.
        if F.isTransposed && !G.isTransposed
            return dot(F, G)
        else
            cheb_error("CHEBFUN:CHEBFUN2V:mtimes:sizes", "Dimensions mismatch.")
        end
    elseif F isa ChebFun2v && G isa ChebFun2
        return mtimes(G, F)
    else
        cheb_error("CHEBFUN:CHEBFUN2V:mtimes:inputs",
                   "CHEBFUN2V can only mtimes to CHEBFUN2V or double")
    end
end
mtimes(F::ChebFun2v, G) = _c2v_mtimes(F, G)
mtimes(F::ChebFun2v, G::SeparableApprox) = _c2v_mtimes(F, G)
mtimes(F::_C2vNum, G::ChebFun2v) = _c2v_mtimes(F, G)

*(F::ChebFun2v, G::_C2vArg) = mtimes(F, G)
*(F::Union{Number,AbstractArray{<:Number}}, G::ChebFun2v) = mtimes(F, G)

# ----------------------------------------------------------------- divide ----
"""
    rdivide(F, G)  /  F ./ G

Pointwise right divide for CHEBFUN2V objects (port of @chebfun2v/rdivide.m):
componentwise for two CHEBFUN2V objects, each component by a CHEBFUN2 or a
double, or a CHEBFUN2 or double divided by each component.
"""
function _c2v_rdivide(F, G)
    # Empty check:
    if _c2v_isempty(F) || _c2v_isempty(G)
        return chebfun2v()
    end
    if F isa ChebFun2v && G isa ChebFun2v
        nF = F.nComponents
        nG = G.nComponents
        if nF != nG
            cheb_error("CHEBFUN:CHEBFUN2V:rdivide:dim", "Dimension mismatch.")
        end
        F = _c2v_copy(F)
        for jj in 1:nF
            F.components[jj] = rdivide(F.components[jj], G.components[jj])
        end
        return F
    elseif F isa ChebFun2v && (G isa ChebFun2 || G isa _C2vNum)
        nF = F.nComponents
        F = _c2v_copy(F)
        for jj in 1:nF
            F.components[jj] = rdivide(F.components[jj], G)
        end
        return F
    elseif G isa ChebFun2v && (F isa ChebFun2 || F isa _C2vNum)
        H = _c2v_copy(G)
        nG = G.nComponents
        for jj in 1:nG
            H.components[jj] = rdivide(F, H.components[jj])
        end
        return H
    else
        cheb_error("CHEBFUN:CHEBFUN2V:rdivide:inputs", "Unrecognized input arguments.")
    end
end
rdivide(F::ChebFun2v, G) = _c2v_rdivide(F, G)
rdivide(F::ChebFun2v, G::SeparableApprox) = _c2v_rdivide(F, G)
rdivide(F::_C2vNum, G::ChebFun2v) = _c2v_rdivide(F, G)

"""
    ldivide(F, G)  /  F .\\ G

Pointwise left divide for CHEBFUN2V objects (port of @chebfun2v/ldivide.m).
"""
function _c2v_ldivide(F, G)
    if _c2v_isempty(F) || _c2v_isempty(G)
        return chebfun2v()
    end
    if F isa _C2vNum                        # DOUBLE .\ CHEBFUN2V
        nG = G.nComponents
        Gc = G.components
        H = _c2v_copy(G)
        for j in 1:nG
            H.components[j] = ldivide(F, Gc[j])
        end
        return H
    elseif G isa _C2vNum                    # CHEBFUN2V .\ DOUBLE
        # (MATLAB has the typo Fc = F.nComponents here, which makes this
        # branch fail; the evident intent, Fc = F.components, is used.)
        nF = F.nComponents
        Fc = F.components
        H = _c2v_copy(F)
        for j in 1:nF
            H.components[j] = ldivide(Fc[j], G)
        end
        return H
    else                                    # CHEBFUN2V .\ CHEBFUN2V
        nF = get(F, "nComponents")
        nG = get(G, "nComponents")
        if nF != nG
            cheb_error("CHEBFUN:CHEBFUN2V:ldivide:dimensionMismatch",
                       "CHEBFUN2V do not have the same number of components.")
        end
        H = _c2v_copy(F)
        for j in 1:nF
            H.components[j] = ldivide(F.components[j], G.components[j])
        end
        return H
    end
end
ldivide(F::ChebFun2v, G) = _c2v_ldivide(F, G)
ldivide(F::ChebFun2v, G::SeparableApprox) = _c2v_ldivide(F, G)
ldivide(F::_C2vNum, G::ChebFun2v) = _c2v_ldivide(F, G)

"""
    mldivide(c, G)  /  c \\ G

Left divide of a CHEBFUN2V by a scalar (port of @chebfun2v/mldivide.m).
"""
function _c2v_mldivide(f, G)
    if _c2v_isempty(f) || _c2v_isempty(G)
        return chebfun2v()
    end
    if !(f isa _C2vNum)
        cheb_error("CHEBFUN:CHEBFUN2V:mldivide:nonScalar", "Division must be by a scalar.")
    end
    H = _c2v_copy(G)
    for j in 1:G.nComponents
        H.components[j] = mldivide(f, G.components[j])
    end
    return H
end
mldivide(f::ChebFun2v, G::_C2vArg) = _c2v_mldivide(f, G)
mldivide(f::ChebFun2v, G::SeparableApprox) = _c2v_mldivide(f, G)
mldivide(f::_C2vNum, G::ChebFun2v) = _c2v_mldivide(f, G)

"""
    mrdivide(F, g)  /  F / g

Right divide of a CHEBFUN2V by a scalar or a CHEBFUN2 (port of
@chebfun2v/mrdivide.m).
"""
function _c2v_mrdivide(F, g)
    if _c2v_isempty(F) || _c2v_isempty(g)
        return chebfun2v()
    end
    if !(g isa _C2vNum) && !(g isa ChebFun2)
        cheb_error("CHEBFUN:CHEBFUN2V:mrdivide:nonScalar", "Division must be scalar valued.")
    end
    H = _c2v_copy(F)
    if g isa _C2vNum
        for j in 1:F.nComponents
            H.components[j] = mrdivide(F.components[j], g)
        end
    else
        for j in 1:F.nComponents
            H.components[j] = rdivide(F.components[j], g)
        end
    end
    return H
end
mrdivide(F::ChebFun2v, g::_C2vArg) = _c2v_mrdivide(F, g)
mrdivide(F::_C2vNum, g::ChebFun2v) = _c2v_mrdivide(F, g)

/(F::ChebFun2v, G::_C2vArg) = mrdivide(F, G)
/(F::Union{Number,AbstractArray{<:Number}}, G::ChebFun2v) = mrdivide(F, G)
\(F::ChebFun2v, G::_C2vArg) = mldivide(F, G)
\(F::Union{Number,AbstractArray{<:Number}}, G::ChebFun2v) = mldivide(F, G)

# ------------------------------------------------------------------- power ---
"""
    power(F, G)  /  F .^ G

Componentwise power of a CHEBFUN2V by a scalar, or of a scalar by a
CHEBFUN2V (port of @chebfun2v/power.m).
"""
function _c2v_power(F, G)
    if _c2v_isempty(F) || _c2v_isempty(G)
        return chebfun2v()
    end
    if F isa _C2vNum                        # scalar . ^ CHEBFUN2V
        if length(F) == 1
            scalar = F isa Number ? F : first(F)
            H = _c2v_copy(G)
            for jj in 1:H.nComponents
                H.components[jj] = power(scalar, G.components[jj])
            end
            return H
        else
            cheb_error("CHEBFUN:CHEBFUN2V:power:double", "Dimension mismatch.")
        end
    elseif G isa _C2vNum                    # CHEBFUN2V . ^ scalar
        if length(G) == 1
            scalar = G isa Number ? G : first(G)
            H = _c2v_copy(F)
            for jj in 1:F.nComponents
                H.components[jj] = power(F.components[jj], scalar)
            end
            return H
        else
            cheb_error("CHEBFUN:CHEBFUN2V:power:double", "CHEBFUN2V and double size mismatch.")
        end
    elseif F isa ChebFun2v && G isa ChebFun2v   # CHEBFUN2V.^CHEBFUN2V
        cheb_error("CHEBFUN:CHEBFUN2V:power:size", "CHEBFUN2V dimension mismatch.")
    else
        cheb_error("CHEBFUN:CHEBFUN2V:power:inputs", "Unrecognized input arguments.")
    end
end
power(F::ChebFun2v, G) = _c2v_power(F, G)
power(F::ChebFun2v, G::SeparableApprox) = _c2v_power(F, G)
power(F::_C2vNum, G::ChebFun2v) = _c2v_power(F, G)

# ------------------------------------------------------------ vector calculus
"""
    cross(F, G)

Cross product of two CHEBFUN2V objects: for two components the scalar
`F1*G2 - F2*G1` (a CHEBFUN2), for three components a CHEBFUN2V (port of
@chebfun2v/cross.m).
"""
function cross(F::ChebFun2v, G::ChebFun2v)
    # Empty check:
    if isempty(F) || isempty(G)
        return chebfun2v()
    end
    Fc = F.components
    Gc = G.components
    if F.nComponents == 2 && G.nComponents == 2      # 2D curl
        return minus(times(Fc[1], Gc[2]), times(Fc[2], Gc[1]))
    elseif F.nComponents == 3 && G.nComponents == 3  # 3D curl
        return vertcat(minus(times(Fc[2], Gc[3]), times(Fc[3], Gc[2])),
                       minus(times(Fc[3], Gc[1]), times(Fc[1], Gc[3])),
                       minus(times(Fc[1], Gc[2]), times(Fc[2], Gc[1])))
    else
        cheb_error("CHEBFUN:CHEBFUN2V:cross:components",
                   "CHEBFUN2V objects must be both 2- or 3-vectors.")
    end
end

"""
    dot(F, G)

Dot product of two CHEBFUN2V objects with the same number of components:
the CHEBFUN2 `sum_j F_j .* G_j` (port of @chebfun2v/dot.m).
"""
function dot(F::ChebFun2v, G::ChebFun2v)
    # Empty check:
    isempty(F) && return F
    isempty(G) && return G
    nF = F.nComponents
    nG = G.nComponents
    if nG != nF
        cheb_error("CHEBFUN:CHEBFUN2V:dot:components",
                   "CHEBFUN2V object should have the same number of components.")
    end
    Fc = copy(F.components)
    Gc = G.components
    for jj in 1:nF
        Fc[jj] = times(Fc[jj], Gc[jj])
    end
    H = Fc[1]
    for jj in 2:nF
        H = plus(H, Fc[jj])
    end
    return H
end

"""
    curl(F)

Curl of a CHEBFUN2V: `diff(F2, 1, 2) - diff(F1, 1, 1)` (a CHEBFUN2) for two
components, the vector curl (a CHEBFUN2V) of `[F1; F2; F3]` with
`d/dz = 0` for three components (port of @chebfun2v/curl.m).
"""
function curl(F::ChebFun2v)
    # Empty check:
    isempty(F) && return chebfun2v()
    Fc = F.components
    if F.nComponents == 2   # 2D curl
        return minus(diff(Fc[2], 1, 2), diff(Fc[1], 1, 1))
    else                    # 3D curl
        return vertcat(diff(Fc[3], 1, 1), uminus(diff(Fc[3], 1, 2)),
                       minus(diff(Fc[2], 1, 2), diff(Fc[1], 1, 1)))
    end
end

"""
    diff(F::ChebFun2v, n = 1, dim = 1)

Derivative of each component of a CHEBFUN2V: n-th derivative in y (dim = 1)
or x (dim = 2) (port of @chebfun2v/diff.m).
"""
function diff(F::ChebFun2v, n = 1, dim = 1)
    # Empty check:
    isempty(F) && return F
    # Default to first derivative:
    if n === nothing || (n isa AbstractArray && isempty(n))
        n = 1
    end
    F = _c2v_copy(F)
    for j in 1:F.nComponents
        F.components[j] = diff(F.components[j], n, dim)
    end
    return F
end

"""diffx(F::ChebFun2v, n = 1): derivative in x (port of @chebfun2v/diffx.m)."""
diffx(F::ChebFun2v, n = 1) = diff(F, n, 2)

"""diffy(F::ChebFun2v, n = 1): derivative in y (port of @chebfun2v/diffy.m)."""
diffy(F::ChebFun2v, n = 1) = diff(F, n, 1)

"""
    divergence(F)

Divergence of a CHEBFUN2V, `diff(F1, 1, 2) + diff(F2, 1, 1)` (a third
component is ignored) (port of @chebfun2v/divergence.m).
"""
function divergence(F::ChebFun2v)
    # Empty check:
    isempty(F) && return chebfun2()
    Fc = F.components
    return plus(diff(Fc[1], 1, 2), diff(Fc[2], 1, 1))
end

"""
    div(F::ChebFun2v)

Divergence of a CHEBFUN2V (port of @chebfun2v/div.m), same as
`divergence(F)`.
"""
Base.div(F::ChebFun2v) = divergence(F)

"""
    divgrad(F)

`diff(F1, [2, 0]) + diff(F2, [0, 2])` for a CHEBFUN2V with two components
(port of @chebfun2v/divgrad.m).
"""
function divgrad(F::ChebFun2v)
    nComponents = F.nComponents
    if nComponents > 2
        cheb_error("CHEBFUN:CHEBFUN2V:divgrad:components",
                   "Command is not defined for CHEBFUN2V objects with >2 components.")
    end
    Fc = F.components
    return plus(diff(Fc[1], [2, 0]), diff(Fc[2], [0, 2]))
end

"""
    jacobian(F::ChebFun2v)

Determinant of the Jacobian matrix of a CHEBFUN2V with two components (port
of @chebfun2v/jacobian.m).  Returns `[]` for an empty CHEBFUN2V.
"""
function jacobian(F::ChebFun2v)
    # Empty check:
    isempty(F) && return Float64[]
    if F.nComponents == 3
        cheb_error("CHEBFUN:CHEBFUN2V:jacobian:notSquare", "Jacobian matrix is not square.")
    end
    Fx = diff(F, 1, 2)
    Fy = diff(F, 1, 1)
    Fxc = Fx.components
    Fyc = Fy.components
    return minus(times(Fxc[1], Fyc[2]), times(Fyc[1], Fxc[2]))
end

"""
    laplacian(F::ChebFun2v)

Laplacian of each component of a CHEBFUN2V (port of
@chebfun2v/laplacian.m).
"""
function laplacian(F::ChebFun2v)
    # Empty check:
    isempty(F) && return chebfun2v()
    return plus(diff(F, 2, 1), diff(F, 2, 2))
end

"""
    normal(F)
    normal(F, "unit")

Normal vector `cross(diff(F, 1, 2), diff(F, 1, 1))` to the parametric
surface F(x, y) (port of @chebfun2v/normal.m).  With "unit" an error is
thrown if the normal vector vanishes.
"""
function normal(F::ChebFun2v, varargin...)
    N = cross(diff(F, 1, 2), diff(F, 1, 1))
    if length(varargin) > 0
        if _sa_streq(varargin[1], "unit")
            if get(N, "nComponents") == 2
                r = roots(N)
                if !isempty(r) || norm(N) == 0
                    cheb_error("CHEBFUN:CHEBFUN2V:normal:zeroNormal1", "Normal vector is zero.")
                end
                N = rdivide(N, abs(N))
            elseif norm(N) == 0
                cheb_error("CHEBFUN:CHEBFUN2V:normal:zeroNormal2", "Normal vector is zero")
            end
        else
            cheb_error("CHEBFUN:CHEBFUN2V:normal:badInput", "Second argument is not recognised.")
        end
    end
    return N
end

"""
    norm(F::ChebFun2v)

Frobenius norm of a CHEBFUN2V: `sqrt(sum_j norm(F_j)^2)` computed from the
singular values of the components (port of @chebfun2v/norm.m).  Returns
`[]` for an empty CHEBFUN2V.
"""
function norm(F::ChebFun2v)
    # Empty check:
    isempty(F) && return Float64[]
    nF = F.nComponents
    v = 0.0
    for jj in 1:nF
        v = v + sum(svd(F.components[jj]; nargout = 1) .^ 2)
    end
    return sqrt(v)
end

"""
    integral(F::ChebFun2v, c::ChebFun)

Line integral of the vector field F (two components; a third one is ignored
with a warning) along the complex-valued CHEBFUN curve c (port of
@chebfun2v/integral.m).
"""
function integral(F::ChebFun2v, c::ChebFun)
    if F.nComponents == 3
        cheb_warn("CHEBFUN:CHEBFUN2V:integral:thirdComponent",
                  "Ignoring third component of chebfun2v.")
    end
    # Make chebfuns out of the components restricted to the curve:
    pref = chebfunpref()
    pref.techPrefs.chebfuneps = eps() * vscale(c)
    F1 = F.components[1]
    F2 = F.components[2]
    F1_handle = VecOp(t -> (ct = feval(c, t); _c2v_colvals(feval(F1, real(ct), imag(ct)))))
    F2_handle = VecOp(t -> (ct = feval(c, t); _c2v_colvals(feval(F2, real(ct), imag(ct)))))
    F1c = chebfun(F1_handle, c.domain, pref)
    F2c = chebfun(F2_handle, c.domain, pref)
    # Line integral:
    dc = diff(c)
    return sum(plus(times(F1c, real(dc)), times(F2c, imag(dc))))
end
_c2v_colvals(v::Number) = [v]
_c2v_colvals(v::AbstractArray) = vec(v)

"""
    box = minandmax2est(F::ChebFun2v, N = 33)

Estimates of the minimum and maximum of each component of a CHEBFUN2V
(port of @chebfun2v/minandmax2est.m): `[min1, max1, min2, max2, ...]`.
"""
function minandmax2est(f::ChebFun2v, N = nothing)
    box = Float64[]
    # Check for empty:
    isempty(f) && return box
    if N === nothing || (N isa AbstractArray && isempty(N))
        N = 33
    end
    for jj in 1:f.nComponents
        box = vcat(box, vec(minandmax2est(f.components[jj], N)))
    end
    return box
end

# ------------------------------------------------------------ evaluation -----
"""
    feval(F::ChebFun2v, x, y)  /  F(x, y)

Evaluate a CHEBFUN2V at the points (x, y): an `nComponents x length(x)`
matrix (port of @chebfun2v/feval.m).  Returns `[]` for an empty CHEBFUN2V.
"""
function feval(F::ChebFun2v, x, y)
    # Empty check:
    isempty(F) && return Float64[]
    nF = F.nComponents
    rows = [_c2v_rowvals(feval(F.components[jj], x, y)) for jj in 1:nF]
    return reduce(vcat, rows)
end
_c2v_rowvals(v::Number) = fill(v, 1, 1)
_c2v_rowvals(v::AbstractArray) = reshape(collect(v), 1, :)

"""
    get(F::ChebFun2v, prop)

GET method for CHEBFUN2V objects (port of @chebfun2v/get.m): `prop` is
"components", "nComponents" or "isTransposed".
"""
function get(f::ChebFun2v, propName)
    p = String(propName)
    if p == "components"
        return f.components
    elseif p == "nComponents"
        return f.nComponents
    elseif p == "isTransposed"
        return f.isTransposed
    else
        cheb_error("CHEBFUN:CHEBFUN2V:get:propName", "$p is not a valid CHEBFUN2V property.")
    end
end

"""
    size(F::ChebFun2v)          -> (K, M, N)
    size(F::ChebFun2v, dim)

Size of a CHEBFUN2V (port of @chebfun2v/size.m): `(nComponents, Inf, Inf)`
for a column CHEBFUN2V and `(Inf, Inf, nComponents)` for a row one.
`()` for an empty CHEBFUN2V.
"""
function size(F::ChebFun2v)
    isempty(F) && return ()
    K, M, N = _c2v_size(F)
    return (K, M, N)
end
function size(F::ChebFun2v, dim::Integer)
    isempty(F) && return Float64[]
    K, M, N = _c2v_size(F)
    if dim == 1
        return K
    elseif dim == 2
        return M
    elseif dim == 3
        return N
    else
        cheb_error("CHEBFUN:CHEBFUN2V:size:dim", "Unrecognised dimension.")
    end
end
function _c2v_size(F::ChebFun2v)
    nF = F.nComponents
    if !F.isTransposed
        return (Float64(nF), Inf, Inf)
    else
        return (Inf, Inf, Float64(nF))
    end
end

"""
    F(k)          (k = 1, 2, 3: the k-th component, a CHEBFUN2)
    F(x, y)       (evaluation, see `feval`)
    F(g)          (composition with a CHEBFUN, CHEBFUN2 or CHEBFUN2V g)
    F(gx, gy)     (composition with two CHEBFUN or CHEBFUN2 objects)

Port of @chebfun2v/subsref.m ("()" indexing).  `F.components` etc. are the
fields; `get(F, prop)` the "." case.
"""
function (F::ChebFun2v)(x)
    # Empty check:
    isempty(F) && return Float64[]
    if x isa ChebFun
        if size(x, 2) == 1
            return compose(horzcat(real(x), imag(x)), F)
        elseif size(x, 2) == 2
            return compose(horzcat(x[:, 1], x[:, 2]), F)
        else
            cheb_error("CHEBFUN:CHEBFUN2:subsref:ChebfunSize",
                       "Can compose only with a CHEBFUN with values in C or R^2.")
        end
    elseif x isa SeparableApprox || _sa_iscomposable(x)
        return compose(x, F)
    elseif x isa ChebFun2v
        return compose(x, F)
    elseif x isa _C2vNum
        if all(x .== 1)
            return F.components[1]
        elseif all(x .== 2)
            return F.components[2]
        elseif all(x .== 3) && F.nComponents >= 3
            return F.components[3]
        else
            cheb_error("CHEBFUN:CHEBFUN2V:subsref:index",
                       "CHEBFUN2V only contains two/three components")
        end
    else
        cheb_error("CHEBFUN:CHEBFUN2V:subsref:unexpectedType", "Unexpected index.")
    end
end

function (F::ChebFun2v)(x, y)
    # Empty check:
    isempty(F) && return Float64[]
    if (_sa_isnumericarg(x) || _sa_iscolon(x)) && (_sa_isnumericarg(y) || _sa_iscolon(y))
        return feval(F, x, y)
    elseif x isa ChebFun && y isa ChebFun
        return compose(horzcat(x, y), F)
    elseif x isa ChebFun2 && y isa ChebFun2
        return compose(vertcat(x, y), F)
    elseif _sa_iscomposable(x) && _sa_iscomposable(y)
        return compose(vertcat(x, y), F)
    else
        cheb_error("CHEBFUN:CHEBFUN2V:subsref:input", "Unrecognized input.")
    end
end

getindex(F::ChebFun2v, k) = F(k)
getindex(F::ChebFun2v, x, y) = F(x, y)

"""
    subsref(F::ChebFun2v, "()", args...), subsref(F, ".", prop)

Port of @chebfun2v/subsref.m in function form.
"""
function subsref(F::ChebFun2v, typ::AbstractString, subs...)
    if typ == "()"
        return F(subs...)
    elseif typ == "."
        return get(F, subs[1])
    else
        cheb_error("CHEBFUN:CHEBFUN2V:subsref:unexpectedType",
                   "??? Unexpected index.type of $typ")
    end
end

# ----------------------------------------------------------- concatenation ---
"""
    horzcat(F::ChebFun2v, ...)  /  [F G]

Horizontal concatenation of CHEBFUN2V objects is not supported (port of
@chebfun2v/horzcat.m).
"""
function _c2v_horzcat(varargin...)
    cheb_error("CHEBFUN:CHEBFUN2V:horzcat:notSupported",
               "Horizontal concatenation of CHEBFUN2V objects is not supported.")
end
horzcat(F::ChebFun2v, varargin...) = _c2v_horzcat(F, varargin...)
hcat(F::ChebFun2v, varargin...) = _c2v_horzcat(F, varargin...)

"""
    vertcat(F::ChebFun2v, g)  /  [F; g]
    vertcat(c::Number, G::ChebFun2v)  /  [c; G]

Vertical concatenation of a CHEBFUN2V and a CHEBFUN2 or a number, making a
CHEBFUN2V with one more component (port of @chebfun2v/vertcat.m).
"""
function _c2v_vertcat(F, G)
    # Empty check:
    if _c2v_isempty(F) || _c2v_isempty(G)
        return chebfun2v()
    end
    if G isa Number
        Fc = F.components
        dom = Fc[1].domain
        G = chebfun2(G, Fc[1].domain)
    elseif F isa Number
        Gc = G.components
        dom = Gc[1].domain
        F = chebfun2(F, Gc[1].domain)
    elseif G isa ChebFun2
        if !domainCheck(F.components[1], G)
            cheb_error("CHEBFUN:CHEBFUN2V:vertcat:domain", "Inconsistent domains.")
        end
        dom = G.domain
    else
        cheb_error("CHEBFUN:CHEBFUN2V:vertcat:notSupported",
                   "Vertical concatenation of these objects is not supported.")
    end
    if F isa ChebFun2v
        op = Any[F.components..., G]
    else
        op = Any[F, G.components...]
    end
    return chebfun2v(op, dom)
end
vertcat(F::ChebFun2v, G) = _c2v_vertcat(F, G)
vertcat(F::Number, G::ChebFun2v) = _c2v_vertcat(F, G)
vcat(F::ChebFun2v, G::Union{Number,SeparableApprox,ChebFun2v}) = vertcat(F, G)
vcat(F::Number, G::ChebFun2v) = vertcat(F, G)

# ------------------------------------------------------------------- ode45 ---
"""
    sol = ode45(F::ChebFun2v, tspan, y0, opts...)
    t, y = ode45(F, tspan, y0, ...; nargout = 2)
    t, y, x, ys, ie = ode45(F, tspan, y0, ...; nargout = 5)

Solve the autonomous ODE `(x', y') = F(x, y)` (or with three components
`(x', y', z') = F(x, y)` using the first two) with the MATLAB-compatible
ode45 of src/odesolvers, and represent the trajectory as a complex-valued
CHEBFUN `y(t) = x(t) + i y(t)` (a three-column CHEBFUN for three components)
(port of @chebfun2v/ode45.m).  Extra arguments are ODESET name-value pairs.
`nargout = 1` returns the solution structure with fields x = t (a CHEBFUN)
and y.
"""
function ode45(F::ChebFun2v, tspan::AbstractVector{<:Real}, init, varargin...;
               nargout::Int = 1)
    # Empty check:
    isempty(F) && return Float64[]

    nF = F.nComponents
    dom = F.components[1].domain
    prefs = chebfunpref()
    abstol = 100 * prefs.techPrefs.chebfuneps
    reltol = 1e8 * abstol

    # Only solve until the trajectory leaves the domain:
    ind(y) = (y[1] >= dom[1]) * (y[1] <= dom[2]) * (y[2] >= dom[3]) * (y[2] <= dom[4])
    g(t, y) = vec(feval(F, y[1], y[2])) .* ind(y)

    opts = odeset("RelTol", reltol, "AbsTol", abstol)
    if length(varargin) > 0
        opts = odeset(opts, varargin...)
    end
    sol = ode45(g, tspan, init, opts)

    tspan = Float64.(vec(collect(tspan)))
    tvec = vec(sol.x)
    if abs(tvec[end] - tspan[end]) > abstol
        # The solution did not reach the final time: truncate tspan.
        for jj in length(tspan):-1:1
            if tvec[end] <= tspan[jj]
                deleteat!(tspan, jj)
            end
        end
        tspan = [tspan; tvec[end]]
    end

    if isfield(sol, "xe")
        tvec = vec(sol.xe)
        if !isempty(tvec)
            tspan = [tspan; tvec]
            tspan = munique(sort(tspan))
        end
    end

    # (MATLAB: t = chebfun(tspan([1 end]), tspan) with a ROW vector of values,
    # i.e. a constant array-valued CHEBFUN [tspan(1), tspan(end)].)
    t = chebfun([tspan[1] tspan[end]], tspan)
    if any(isnan, sol.y)
        cheb_error("CHEBFUN:CHEBFUN2V:ode45:nan", "IVP returned NaN, try shorter time domain.")
    end
    ys = sol.y
    if size(ys, 2) == 2
        y = chebfun(ys[:, 1] .+ im .* ys[:, 2] .+ eps() * im, tspan)
    else
        y = chebfun(vec(ys[1, :]) .+ im .* vec(ys[2, :]) .+ eps() * im, tspan)
    end
    if nF == 3
        if size(ys, 2) == 2
            y = chebfun(ys, tspan)
        else
            y = chebfun(permutedims(ys), tspan)
        end
    end

    if nargout > 1
        if nargout == 2
            return t, y
        else
            return t, y, sol.x, sol.y, (isfield(sol, "ie") ? sol.ie : Int[])
        end
    else
        cheb_sol = copy(sol)
        cheb_sol.x = t
        cheb_sol.y = y
        return cheb_sol
    end
end

ode45(F::ChebFun2v, tspan::Domain, init, varargin...; nargout::Int = 1) =
    ode45(F, collect(Float64, tspan), init, varargin...; nargout = nargout)

# ---------------------------------------------------------- plotting data ----
# The graphical methods quiver, quiver3 and surf: these functions return the
# data that MATLAB would plot (an MStruct) instead of drawing (cf. surfData
# etc. for SEPARABLEAPPROX objects in plotdata.jl).

# Split off the 'numpts' option.
function _c2v_numpts(numpts, varargin)
    args = Any[varargin...]
    argin = Any[]
    while !isempty(args)
        if _sa_streq(args[1], "numpts")
            numpts = args[2]
            deleteat!(args, 1:2)
        else
            push!(argin, popfirst!(args))
        end
    end
    return numpts, argin
end

"""
    data = quiverData(F::ChebFun2v, ...)
    data = quiverData(F, "numpts", n)
    data = quiverData(xx, yy, F, ...)

Data of QUIVER(F) for a CHEBFUN2V with two components (port of the data part
of @chebfun2v/quiver.m): an MStruct with fields `x`, `y` (the arrow
locations; by default an n x n uniform grid of the domain, n = 10), `u`, `v`
(the components there), `axis` (1.1*domain) and `options` (remaining
plotting options).  A CHEBFUN2V with three components gives the
`quiver3Data`.
"""
function quiverData(F::ChebFun2v, varargin...)
    numpts, argin = _c2v_numpts(10, varargin)
    # Empty check:
    isempty(F) && return MStruct()
    nF = F.nComponents
    if nF == 3
        # Call quiver3 instead.
        return quiver3Data(F, argin...)
    end
    dom = F.components[1].domain
    x = linspace(dom[1], dom[2], numpts)
    y = linspace(dom[3], dom[4], numpts)
    xx, yy = _sa_meshgrid(x, y)
    return quiverData(xx, yy, F, argin...)
end

function quiverData(xx::AbstractArray, yy::AbstractArray, F::ChebFun2v, varargin...)
    numpts, argin = _c2v_numpts(10, varargin)
    nF = F.nComponents
    if nF == 3
        # Call quiver3 instead.
        return quiver3Data(F, argin...)
    end
    F1 = F.components[1]
    F2 = F.components[2]
    vals1 = feval(F1, xx, yy)
    vals2 = feval(F2, xx, yy)
    dom = F1.domain
    return MStruct(x = xx, y = yy, u = vals1, v = vals2, axis = 1.1 .* dom, options = argin)
end

"""
    data = quiver3Data(F::ChebFun2v, ...)
    data = quiver3Data(F, "numpts", n)
    data = quiver3Data(zz, F, ...)
    data = quiver3Data(xx, yy, zz, F, ...)

Data of QUIVER3(F) for a CHEBFUN2V with three components (port of the data
part of @chebfun2v/quiver3.m): an MStruct with fields `x`, `y`, `z` (the
arrow locations; by default an n x n uniform grid of the domain with z = 0,
n = 20), `u`, `v`, `w` (the components) and `options`.  A CHEBFUN2V with two
components gives the `quiverData`.
"""
function quiver3Data(F::ChebFun2v, varargin...)
    numpts, argin = _c2v_numpts(20, varargin)
    # Empty check:
    isempty(F) && return MStruct()
    nF = F.nComponents
    if nF == 2
        return quiverData(F, argin...)
    end
    dom = F.components[1].domain
    x = linspace(dom[1], dom[2], numpts)
    y = linspace(dom[3], dom[4], numpts)
    xx, yy = _sa_meshgrid(x, y)
    zz = zeros(size(xx))
    vals1 = feval(F.components[1], xx, yy)
    vals2 = feval(F.components[2], xx, yy)
    vals3 = feval(F.components[3], xx, yy)
    return MStruct(x = xx, y = yy, z = zz, u = vals1, v = vals2, w = vals3, options = argin)
end

# quiver3(zz, F): arrows at the heights zz over the default grid.  (In
# MATLAB this branch fails with `F.nComponents` of a double; the evident
# intent is ported.)
function quiver3Data(zz::AbstractArray, F::ChebFun2v, varargin...)
    numpts, argin = _c2v_numpts(20, varargin)
    nF = F.nComponents
    if nF == 2
        return quiverData(F, argin...)
    end
    dom = F.components[1].domain
    x = linspace(dom[1], dom[2], numpts)
    y = linspace(dom[3], dom[4], numpts)
    xx, yy = _sa_meshgrid(x, y)
    vals1 = feval(F.components[1], xx, yy)
    vals2 = feval(F.components[2], xx, yy)
    vals3 = feval(F.components[3], xx, yy)
    return MStruct(x = xx, y = yy, z = zz, u = vals1, v = vals2, w = vals3, options = argin)
end

function quiver3Data(xx::AbstractArray, yy::AbstractArray, zz::AbstractArray, F::ChebFun2v,
                     varargin...)
    numpts, argin = _c2v_numpts(20, varargin)
    dom = F.components[1].domain
    xdata = linspace(dom[1], dom[2], size(xx, 1))
    ydata = linspace(dom[3], dom[4], size(yy, 2))
    mxdata, mydata = _sa_meshgrid(xdata, ydata)
    vals1 = feval(F.components[1], mxdata, mydata)
    vals2 = feval(F.components[2], mxdata, mydata)
    vals3 = feval(F.components[3], mxdata, mydata)
    return MStruct(x = xx, y = yy, z = zz, u = vals1, v = vals2, w = vals3, options = argin)
end

"""
    data = surfData(F::ChebFun2v, ...)
    data = surfData(F, "-k")

Data of SURF(F) for a CHEBFUN2V with three components, the parametric
surface (F1, F2, F3) (port of the data part of @chebfun2v/surf.m): the
`surfData(F1, F2, F3, ...)` MStruct (fields `x`, `y`, `z`, `C`, `options`,
on a 200 x 200 uniform grid).  With a line style (e.g. "-k") the images of
the four sides of the domain (100 Chebyshev points each) are added in the
field `lines` (a vector of n x 3 matrices [x y z]), with `linestyle` and
`color`.
"""
function surfData(F::ChebFun2v, varargin...)
    numpts = 100
    isempty(F) && return surfData(chebfun2())
    nF = F.nComponents
    if nF == 2
        cheb_error("CHEBFUN:CHEBFUN2V:surf:notEnoughComponents",
                   "CHEBFUN2V does not represent a surface as it has only two components")
    end
    F1 = F.components[1]
    F2 = F.components[2]
    F3 = F.components[3]
    if !isempty(varargin) && varargin[1] isa AbstractString && length(varargin[1]) < 5
        ll = String[m.match for m in eachmatch(r"[-:.]+", varargin[1])]
        cc = String[m.match for m in eachmatch(r"[bgrcmykw]", varargin[1])]  # color
        if !isempty(ll)
            if lowercase(ll[1]) == "."
                ll = String[]
            elseif lowercase(ll[1]) == ".-"
                ll[1] = "-"
            end
        end
        plotline = !isempty(ll)   # plot row and col pivot lines?
        if isempty(cc)
            cc = ["k"]
        end
        data = surfData(F1, F2, F3, varargin[2:end]...)
        if plotline
            dom = F1.domain
            x = chebpts(numpts, dom[1:2])
            lft = dom[3] * ones(length(x))
            rght = dom[4] * ones(length(x))
            y = chebpts(numpts, dom[3:4])
            dwn = dom[1] * ones(length(x))
            up = dom[2] * ones(length(x))
            lines = Matrix{Float64}[]
            for (a, b) in ((x, lft), (x, rght), (dwn, y), (up, y))
                push!(lines, hcat(vec(F1(a, b)), vec(F2(a, b)), vec(F3(a, b))))
            end
            data.lines = lines
            data.linestyle = ll[1]
            data.color = cc[1]
        end
        return data
    else
        return surfData(F1, F2, F3, varargin...)
    end
end
