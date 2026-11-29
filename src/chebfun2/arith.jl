# Ports of @chebfun2/compose.m and the arithmetic / elementary-function
# methods of @separableApprox (plus, minus, times, mtimes, rdivide, ldivide,
# mldivide, mrdivide, power, abs, sqrt, exp, log, sin, cos, ..., real, imag,
# conj, complex).

# Eager broadcasting (MATLAB elementwise operators), see src/compat/broadcast.jl.
chebbroadcastable(::Type{<:SeparableApprox}) = true
chebbroadcastable(::Type{ChebFun2v}) = true
chebbroadcastable(::Type{AdChebFun2}) = true
Base.BroadcastStyle(::Type{<:Union{SeparableApprox,ChebFun2v,AdChebFun2}}) = ChebStyle()
Base.broadcastable(f::Union{SeparableApprox,ChebFun2v,AdChebFun2}) = f

# --------------------------------------------------------------- compose -----
# 'cheb', 'trig', 'trigx' or 'trigy' from whether f is periodic in x and y.
function _chebfun2_funtype(isTrig)
    funtype = "cheb"
    if isTrig[1] && isTrig[2]
        funtype = "trig"
    elseif isTrig[1] && !isTrig[2]
        funtype = "trigx"
    elseif !isTrig[1] && isTrig[2]
        funtype = "trigy"
    end
    return funtype
end
_chebfun2_funtypeargs(funtype) = funtype == "cheb" ? () : (funtype,)

"""
    compose(f::ChebFun2, op)
    compose(f::ChebFun2, op, g)

Compose command for CHEBFUN2 objects (port of @chebfun2/compose.m).
`compose(f, op)` returns the CHEBFUN2 that approximates `op(f)` (`op` a
function of one variable, or a CHEBFUN with one column; with 2 or 3 columns
the result is a CHEBFUN2V).  `compose(f, op, g)` approximates `op(f, g)`.
`compose(f, G)` for a CHEBFUN2 or CHEBFUN2V `G` returns G(real(f), imag(f)).
"""
function compose(f::ChebFun2, op, varargin...)
    if op isa ChebFun
        # Composition OP(f) of CHEBFUN2 object f and CHEBFUN OP
        if !isreal(f)
            cheb_error("CHEBFUN:CHEBFUN2:COMPOSE:Complex",
                       "Composition of a CHEBFUN and a complex CHEBFUN2 is not defined.")
        end
        if length(op.domain) > 2
            # If OP has several pieces, OP(CHEBFUN2) might be inaccurate.
            cheb_warn("CHEBFUN:CHEBFUN2:compose:pieces",
                      "The composition of a CHEBFUN with several pieces and a CHEBFUN2\n" *
                      "might be inaccurate.")
        end
        # Check that image(f) is contained in domain(OP):
        vals = minandmax2est(f)         # Estimate of image(f).
        tol = 100 * chebfun2eps() * max(vscale(f), mmaximum(vec([vscale(op);]))) *
              norm(f.domain, Inf)       # Tolerance.
        if !isSubset(vals, op.domain, tol)
            cheb_error("CHEBFUN:CHEBFUN2:COMPOSE:DomainMismatch",
                       "OP(F) is not defined, since image(F) is not contained in domain(OP).")
        end
        nColumns = size(op, 2)
        if nColumns <= 3
            # If f is periodic in x or y, then OP(f) should inherit that:
            funtype = _chebfun2_funtype([isPeriodicTech(f.rows), isPeriodicTech(f.cols)])
            # Compute first entry:
            opcolumn = op[:, 1]
            F = chebfun2(VecOp((x, y) -> feval(opcolumn, feval(f, x, y))), f.domain,
                         _chebfun2_funtypeargs(funtype)...)
            # Add additional components:
            for jj in 2:nColumns
                opc = op[:, jj]
                F = vertcat(F, chebfun2(VecOp((x, y) -> feval(opc, feval(f, x, y))), f.domain,
                                        _chebfun2_funtypeargs(funtype)...))
            end
            return F
        else
            # The CHEBFUN object OP has a wrong number of columns.
            cheb_error("CHEBFUN:CHEBFUN2:COMPOSE:Columns",
                       "The CHEBFUN object must have 1, 2, or 3 columns.")
        end
    elseif op isa ChebFun2 || op isa ChebFun2v
        # Interpret OP(f) as OP(real(f), imag(f))
        F = vertcat(real(f), imag(f))
        return compose(F, op)
    elseif length(varargin) == 0
        # OP has one input variable.
        # If f is periodic in x or y, then OP(f) should inherit that:
        funtype = _chebfun2_funtype([isPeriodicTech(f.rows), isPeriodicTech(f.cols)])
        # Call constructor:
        return chebfun2(VecOp((x, y) -> _sa_applyop(op, feval(f, x, y))), f.domain,
                        _chebfun2_funtypeargs(funtype)...)
    elseif length(varargin) == 1
        # OP has two input variables.
        return _chebfun2_compose2(f, op, varargin[1])
    else
        # Not sure what to do, error:
        cheb_error("CHEBFUN:CHEBFUN2:COMPOSE:OP", "NARGIN(OP) not correct.")
    end
end

# Apply a (scalar) function elementwise to numbers or arrays (MATLAB op(V)).
_sa_applyop(op, A::Number) = op isa VecOp ? _sa_scalar(op.f([A])) : op(A)
_sa_applyop(op, A::AbstractArray) = applyelem(op, A)
_sa_applyop(op, A::Number, B::Number) = op isa VecOp ? _sa_scalar(op.f([A], [B])) : op(A, B)
_sa_applyop(op, A, B) = op isa VecOp ? op.f(A, B) : op.(A, B)
_sa_scalar(v) = v isa AbstractArray ? v[1] : v

# compose(f, op, g) with f a number (MATLAB compose(double, op, chebfun2)).
compose(f::Number, op, g::ChebFun2) = _chebfun2_compose2(f, op, g)

function _chebfun2_compose2(f, op, g)
    # OP(f,g) should be periodic in x or y if both f and g are periodic in
    # that direction. Note that a scalar is periodic in both directions.
    isTrigf = [false, false] # whether f is trig in x and y
    isTrigg = [false, false] # whether g is trig in x and y
    if f isa ChebFun2
        isTrigf = [isPeriodicTech(f.rows), isPeriodicTech(f.cols)]
    elseif f isa Number
        isTrigf = [true, true]
    end
    if g isa ChebFun2
        isTrigg = [isPeriodicTech(g.rows), isPeriodicTech(g.cols)]
    elseif g isa Number
        isTrigg = [true, true]
    end
    funtype = "cheb"
    if isTrigf[1] && isTrigg[1] && isTrigf[2] && isTrigg[2]
        funtype = "trig"
    elseif isTrigf[1] && isTrigg[1]
        funtype = "trigx"
    elseif isTrigf[2] && isTrigg[2]
        funtype = "trigy"
    end
    if g isa Number     # promote
        g = chebfun2(g, f.domain)
    end
    if f isa Number     # promote
        f = chebfun2(f, g.domain)
    end
    # Domain check
    if !domainCheck(f, g)
        cheb_error("CHEBFUN:CHEBFUN2:COMPOSE:DomainIncompatible",
                   "The CHEBFUN2 objects do not share the same domain")
    end
    # Call constructor:
    ff = f
    gg = g
    return chebfun2(VecOp((x, y) -> _sa_applyop(op, feval(ff, x, y), feval(gg, x, y))),
                    f.domain, _chebfun2_funtypeargs(funtype)...)
end

# ------------------------------------------------------------------ plus -----
"""
    plus(f, g)  /  f + g

Plus for SEPARABLEAPPROX objects (port of @separableApprox/plus.m).  F and
G can be scalars or SEPARABLEAPPROX objects.  Two nonzero objects are added
by a compression algorithm (QR of the stacked columns and rows, then SVD).
"""
function plus(f::SeparableApprox, g)
    if _sa_isemptyarg(g)           # SEPARABLEAPPROX + []
        return f
    elseif isempty(f)              # [] + SEPARABLEAPPROX
        return g
    elseif g isa Number            # SEPARABLEAPPROX + DOUBLE
        g = compose(mtimes(0, f), +, g)   # promote double to object class.
        return plus(f, g)
    elseif !(g isa SeparableApprox)       # SEPARABLEAPPROX + ???
        cheb_error("CHEBFUN:SEPARABLEAPPROX:plus:unknown",
                   "Undefined function 'plus' for input arguments of type " *
                   "$(typeof(f)) and $(typeof(g)).")
    else                                  # SEPARABLEAPPROX + SEPARABLEAPPROX
        # Domain Check:
        if !domainCheck(f, g)
            cheb_error("CHEBFUN:SEPARABLEAPPROX:plus:domain", "Inconsistent domains.")
        end
        # Type check:
        if typeof(f) != typeof(g)
            cheb_error("CHEBFUN:SEPARABLEAPPROX:plus:unknown",
                       "Undefined function 'plus' for input arguments of type " *
                       "$(typeof(f)) and $(typeof(g)). Try converting to the same type.")
        end
        # Check for zero SEPARABLEAPPROX objects:
        if iszero(f)
            return g
        elseif iszero(g)
            return f
        else
            # Add together two nonzero SEPARABLEAPPROX objects:
            return _sa_compression_plus(f, g)
        end
    end
end
plus(f, g::SeparableApprox) = plus(g, f)    # ??? + SEPARABLEAPPROX
plus(f::SeparableApprox, g::SeparableApprox) = invoke(plus, Tuple{SeparableApprox,Any}, f, g)

_sa_isemptyarg(g) = g === nothing || (g isa AbstractArray && isempty(g)) ||
    (g isa SeparableApprox && isempty(g))

# Add SEPARABLEAPPROX objects together by a compression algorithm.
# The algorithm is as follows:
# If A = XY^T and B = WZ^T, then A + B = [X W]*[Y Z]^T,
# [Qleft, Rleft] = qr([X W])
# [Qright, Rright] = qr([Y Z])
# A + B = Qleft * (Rleft * Rright') * Qright'
# [U, S, V] = svd( Rleft * Rright' )
# A + B = (Qleft * U) * S * (V' * Qright')     -> new low rank representation
function _sa_compression_plus(f::SeparableApprox, g::SeparableApprox)
    # Hack: Ensure g has the smaller pivot values.
    if minimum(abs, f.pivotValues) < minimum(abs, g.pivotValues)
        # [TODO]: Understand why this works!
        return _sa_compression_plus(g, f)
    end

    fScl = _sa_diagm(1 ./ f.pivotValues)
    gScl = _sa_diagm(1 ./ g.pivotValues)
    cols = horzcat(f.cols, g.cols)
    rows = horzcat(f.rows, g.rows)
    Qcols, Rcols = qr(cols; nargout = 2)
    Qrows, Rrows = qr(rows; nargout = 2)

    Z = zeros(size(fScl, 1), size(gScl, 1))
    D = [fScl Z; transpose(Z) gScl]
    U, S, V = _sa_svd(Rcols * D * transpose(Rrows))
    # Take diagonal from SIGMA:
    s = diag(S)

    # Compress the format if possible.
    # [TODO]: What should EPS be in the tolerance check below?
    vf = vscale(f)
    vg = vscale(g)
    vscl = 2 * max(vf, vg)
    # Remove singular values that fall below eps*vscale:
    idx = findlast(s .> 10 * eps() * vscl)
    if idx === nothing
        # Return 0 separableApprox
        return times(0, f)
    else
        U = U[:, 1:idx]
        V = V[:, 1:idx]
        s = s[1:idx]
        h = copy(f)
        h.cols = mtimes(Qcols, U)
        h.rows = mtimes(Qrows, conj(V))
        # [TODO]: PivotValues have very little meaning after this compression
        # step. For now we assign the singular values as the pivot values.
        h.pivotValues = 1 ./ s
        return h
    end
end

# MATLAB [U, S, V] = svd(A) of a numeric matrix (S a diagonal Matrix).
function _sa_svd(A::AbstractMatrix)
    F = svd(Matrix(A); full = true)
    S = zeros(eltype(F.S), size(A)...)
    for i in eachindex(F.S)
        S[i, i] = F.S[i]
    end
    return F.U, S, Matrix(F.V)
end
# MATLAB [U, S, V] = svd(A, 'econ').
function _sa_svdecon(A::AbstractMatrix)
    F = svd(Matrix(A))
    return F.U, Matrix(Diagonal(F.S)), Matrix(F.V)
end

"""
    minus(f, g)  /  f - g

Subtraction of two SEPARABLEAPPROX objects (port of
@separableApprox/minus.m): f + (-g).
"""
minus(f::SeparableApprox, g) = plus(f, g isa Number ? -g : uminus(g))
minus(f, g::SeparableApprox) = plus(f, uminus(g))
minus(f::SeparableApprox, g::SeparableApprox) = plus(f, uminus(g))

Base.:+(f::SeparableApprox, g::SeparableApprox) = plus(f, g)
Base.:+(f::SeparableApprox, g::Number) = plus(f, g)
Base.:+(f::Number, g::SeparableApprox) = plus(f, g)
Base.:-(f::SeparableApprox, g::SeparableApprox) = minus(f, g)
Base.:-(f::SeparableApprox, g::Number) = minus(f, g)
Base.:-(f::Number, g::SeparableApprox) = minus(f, g)

# ----------------------------------------------------------------- times -----
"""
    times(f, g)  /  f .* g

Pointwise multiplication for SEPARABLEAPPROX objects (port of
@separableApprox/times.m).  F or G may be a double.
"""
function times(f::SeparableApprox, g)
    if g isa Number              # SEPARABLEAPPROX .* DOUBLE
        return mtimes(f, g)
    elseif g isa SeparableApprox
        bol = domainCheck(f, g)
        if bol
            # Grady's faster times for rank 1 functions:
            if length(f) == 1
                C, D, R = cdr(f; nargout = 3)
                h = copy(g)
                onesForC = sqrt.(abs.(D)) * ones(1, length(g))
                onesForR = sign.(D) * onesForC
                h.cols = times(mtimes(C, onesForC), g.cols)
                h.rows = times(mtimes(R, onesForR), g.rows)
                return h
            elseif length(g) == 1
                return times(g, f)
            else
                # Give up, call the constructor:
                return compose(f, *, g)
            end
        else
            cheb_error("CHEBFUN:SEPARABLEAPPROX:times:domain", "Inconsistent domains")
        end
    elseif g isa ChebFun2v
        return mtimes(f, g)
    else
        cheb_error("CHEBFUN:SEPARABLEAPPROX:times:unknown",
                   "Undefined function 'mtimes' for input arguments of type " *
                   "$(typeof(f)) and $(typeof(g)).")
    end
end
times(f, g::SeparableApprox) = times(g, f)
times(f::SeparableApprox, g::SeparableApprox) = invoke(times, Tuple{SeparableApprox,Any}, f, g)

# ---------------------------------------------------------------- mtimes -----
"""
    mtimes(f, g)  /  f * g

`c*F` or `F*c` multiplies a SEPARABLEAPPROX F by a scalar c.  `F*G`
computes the integral of F(s,y)G(x,s) over s (the continuous analogue of
matrix-matrix multiplication); `F*g` with a CHEBFUN g the integral of
F(s,y)g(s) (port of @separableApprox/mtimes.m).
"""
function mtimes(f::SeparableApprox, g)
    if g isa Number                    # SEPARABLEAPPROX * DOUBLE
        h = copy(f)
        if g != 0
            h.pivotValues = h.pivotValues ./ g
        else
            h.cols = times(0, h.cols[:, 1])
            h.rows = times(0, h.rows[:, 1])
            h.pivotValues = Inf
            if !isempty(h.pivotLocations)
                h.pivotLocations = h.pivotLocations[1:1, :]
            end
        end
        return h
    elseif g isa AbstractArray{<:Number}
        if length(g) == 1
            return mtimes(f, g[1])
        end
        cheb_error("CHEBFUN:SEPARABLEAPPROX:mtimes:size", "Sizes are inconsistent.")
    elseif g isa ChebFun                # SEPARABLEAPPROX * CHEBFUN
        cols = f.cols
        rows = f.rows
        fScl = _sa_diagm(1 ./ f.pivotValues)
        X = innerProduct(rows, g)
        return mtimes(mtimes(cols, fScl), X)
    elseif g isa SeparableApprox        # SEPARABLEAPPROX * SEPARABLEAPPROX compute
        # Type check:
        if typeof(f) != typeof(g)
            cheb_error("CHEBFUN:SEPARABLEAPPROX:plus:unknown",
                       "Undefined function 'mtimes' for input arguments of type " *
                       "$(typeof(f)) and $(typeof(g)). Try converting to the same type.")
        end
        # Get the columns and rows of f
        fCols = f.cols
        fRows = f.rows
        f_PivotSigns = _sa_diagm(sign.(f.pivotValues))
        fScl = _sa_diagm(sqrt.(1 ./ abs.(f.pivotValues)))
        # Share out scaling:
        fCols = mtimes(mtimes(fCols, fScl), f_PivotSigns)
        fRows = mtimes(fRows, fScl)
        # Get the columns and rows of g
        gCols = g.cols
        gRows = g.rows
        g_PivotSigns = _sa_diagm(sign.(g.pivotValues))
        gScl = _sa_diagm(sqrt.(1 ./ abs.(g.pivotValues)))
        # Share out scaling:
        gCols = mtimes(gCols, gScl)
        gRows = mtimes(mtimes(gRows, gScl), g_PivotSigns)
        # Compute integral in s.
        X = innerProduct(fRows, gCols)
        # Construct low rank form of the result:
        U, S, V = _sa_svdecon(X)
        h = copy(f)
        h.cols = mtimes(fCols, U)
        h.rows = mtimes(gRows, V)
        h.pivotValues = 1 ./ diag(S)
        return h
    elseif g isa ChebFun2v              # SEPARABLEAPPROX * CHEBFUN2V
        nG = g.nComponents
        h = copy(g)
        gc = g.components
        for jj in 1:nG
            h.components[jj] = times(f, gc[jj])
        end
        return h
    else
        cheb_error("CHEBFUN:SEPARABLEAPPROX:mtimes:unknown",
                   "Undefined function 'mtimes' for input arguments of type " *
                   "$(typeof(f)) and $(typeof(g)).")
    end
end
# ??? * SEPARABLEAPPROX: (g.' * f.').'
mtimes(f::Union{_SANum,ChebFun}, g::SeparableApprox) = transpose(mtimes(transpose(g), transpose(f)))
mtimes(f::SeparableApprox, g::SeparableApprox) =
    invoke(mtimes, Tuple{SeparableApprox,Any}, f, g)

Base.:*(f::SeparableApprox, g::SeparableApprox) = mtimes(f, g)
Base.:*(f::SeparableApprox, g::Union{Number,ChebFun,ChebFun2v}) = mtimes(f, g)
Base.:*(f::Union{Number,ChebFun}, g::SeparableApprox) = mtimes(f, g)

# ---------------------------------------------------------------- divide -----
"""
    rdivide(f, g)  /  f ./ g

Pointwise right divide of SEPARABLEAPPROX objects (port of
@separableApprox/rdivide.m).  F./G with G a double is (1/G)*F; with F a double
and G a SEPARABLEAPPROX it is F/G (G must not vanish); with both
SEPARABLEAPPROX objects the result is computed by the constructor.
"""
function _sa_rdivide(f, g)
    # If either f or g are empty then return an empty SEPARABLEAPPROX object.
    if _sa_isemptyarg(f)
        return f
    elseif _sa_isemptyarg(g)
        return g
    end
    if f isa SeparableApprox && g isa SeparableApprox    # SEPARABLEAPPROX ./ SEPARABLEAPPROX
        if !domainCheck(f, g)
            cheb_error("CHEBFUN:SEPARABLEAPPROX:rdivide:domains", "Domains inconsistent.")
        end
        return compose(f, /, g)
    elseif f isa SeparableApprox && g isa Number           # SEPARABLEAPPROX ./ double
        if g == 0
            cheb_error("CHEBFUN:SEPARABLEAPPROX:rdivide:divByZero",
                       "Division by zero or near zero.")
        end
        return times(f, 1 / g)
    elseif f isa Number && g isa SeparableApprox
        bol, wzero = singleSignTest(g)
        if bol && !wzero
            return compose(f, /, g)
        else
            cheb_error("CHEBFUN:SEPARABLEAPPROX:rdivide:zero",
                       "Attempting to invert a SEPARABLEAPPROX with a root.")
        end
    else
        cheb_error("CHEBFUN:CHEBFUN2:rdivide:badInputs", "Unrecognised operation.")
    end
end
rdivide(f::SeparableApprox, g::SeparableApprox) = _sa_rdivide(f, g)
rdivide(f::SeparableApprox, g::Union{_SANum,Nothing}) = _sa_rdivide(f, g)
rdivide(f::Union{_SANum,Nothing}, g::SeparableApprox) = _sa_rdivide(f, g)

"""
    ldivide(f, g)  /  f .\\ g

Pointwise SEPARABLEAPPROX left array divide (port of
@separableApprox/ldivide.m): `rdivide(g, f)`.
"""
ldivide(f::SeparableApprox, g::Union{_SANum,Nothing}) = rdivide(g, f)
ldivide(f::Union{_SANum,Nothing}, g::SeparableApprox) = rdivide(g, f)
ldivide(f::SeparableApprox, g::SeparableApprox) = rdivide(g, f)

"""
    mrdivide(f, c)  /  f / c

Right scalar divide for SEPARABLEAPPROX objects (port of
@separableApprox/mrdivide.m).
"""
function mrdivide(f::SeparableApprox, g::Union{_SANum,SeparableApprox,ChebFun})
    if g isa Number
        f = copy(f)
        f.pivotValues = f.pivotValues .* g
        return f
    else
        cheb_error("CHEBFUN:SEPARABLEAPPROX:mrdivide:mrdivide",
                   "Not supported. Did you mean ./ ?")
    end
end
Base.:/(f::SeparableApprox, g::Union{Number,ChebFun}) = mrdivide(f, g)
Base.:/(f::SeparableApprox, g::SeparableApprox) = mrdivide(f, g)

"""
    mldivide(c, f)  /  c \\ f

Left divide for SEPARABLEAPPROX objects; only division by scalars is
allowed (port of @separableApprox/mldivide.m).
"""
function mldivide(f::Union{_SANum,Nothing}, g::SeparableApprox)
    # If either f or g are empty then return an empty SEPARABLEAPPROX object.
    if _sa_isemptyarg(f)
        return f
    elseif isempty(g)
        return g
    end
    if !(f isa Number)
        cheb_error("CHEBFUN:SEPARABLEAPPROX:mldivide:nonScalar", "Division must be by a scalar.")
    end
    # Left divide:
    return ldivide(f, g)
end
function mldivide(f::SeparableApprox, g::Union{_SANum,Nothing,SeparableApprox})
    if isempty(f)
        return f
    elseif _sa_isemptyarg(g)
        return g
    end
    cheb_error("CHEBFUN:SEPARABLEAPPROX:mldivide:nonScalar", "Division must be by a scalar.")
end
Base.:\(f::Number, g::SeparableApprox) = mldivide(f, g)
Base.:\(f::SeparableApprox, g::Union{Number,SeparableApprox}) = mldivide(f, g)

# ----------------------------------------------------------------- power -----
"""
    power(f, n)  /  f .^ n

Pointwise power of a SEPARABLEAPPROX (port of @separableApprox/power.m):
F.^G with F a SEPARABLEAPPROX and G a scalar, F a scalar and G a
SEPARABLEAPPROX, or both SEPARABLEAPPROX objects.
"""
function _sa_power(f, n)
    if _sa_isemptyarg(f)    # Check for empty objects.
        return f
    elseif _sa_isemptyarg(n)
        return n
    elseif f isa Number               # double.^SEPARABLEAPPROX
        return compose(f, mpower, n)
    elseif n isa Number               # SEPARABLEAPPROX.^double
        if abs(mround(n) - n) > eps()
            if isreal(f)
                # Positive/negative test.
                bool = singleSignTest(f)[1]  # Returns TRUE if there is no sign change.
                if !bool
                    cheb_error("CHEBFUN:SEPARABLEAPPROX:power:fractional",
                               "Sign change detected. Unable to represent the result.")
                end
            end
        end
        # Call compose of child object:
        return compose(f, mpower, n)
    else                              # SEPARABLEAPPROX.^SEPARABLEAPPROX
        if !domainCheck(f, n)  # Check they're on the same domain.
            cheb_error("CHEBFUN:SEPARABLEAPPROX:power:domain", "Domains must be the same")
        end
        return compose(f, mpower, n)      # Resample and call constructor.
    end
end
power(f::SeparableApprox, n) = _sa_power(f, n)
power(f, n::SeparableApprox) = _sa_power(f, n)
power(f::SeparableApprox, n::SeparableApprox) = _sa_power(f, n)

# MATLAB f^n for a SEPARABLEAPPROX is not defined (mpower); the elementwise
# power is f.^n.
Base.:^(f::SeparableApprox, n::Number) = power(f, n)

# --------------------------------------------------- elementary functions ----
"""
    abs(f::SeparableApprox)

Absolute value of a SEPARABLEAPPROX (port of @separableApprox/abs.m).  This
function does not work if the function passes through or becomes
numerically close to zero.
"""
function Base.abs(f::SeparableApprox)
    isempty(f) && return f
    if isreal(f)
        # Positive/negative test.
        bool = singleSignTest(f)[1]  # Returns TRUE if there is no sign change.
        if !bool
            cheb_error("CHEBFUN:SEPARABLEAPPROX:abs:notSmooth",
                       "Sign change detected. Unable to represent the result.")
        end
    end
    # Still call the constructor in case we missed a change of sign.
    return compose(f, abs)
end

"""
    sqrt(f::SeparableApprox)

Square root of a positive SEPARABLEAPPROX (port of @separableApprox/sqrt.m).
"""
function Base.sqrt(f::SeparableApprox)
    isempty(f) && return f
    if isreal(f)
        # Positive/negative test.
        bool = singleSignTest(f)[1]  # Returns TRUE if there is no sign change.
        if !bool
            cheb_error("CHEBFUN:SEPARABLEAPPROX:sqrt:notSmooth",
                       "Sign change detected. Unable to represent the result.")
        end
    end
    return compose(f, msqrt)
end

"""
    log(f::SeparableApprox)

Natural logarithm of a SEPARABLEAPPROX (port of @separableApprox/log.m).
This function returns an error if the function passes through or becomes
numerically close to zero.
"""
function Base.log(f::SeparableApprox)
    isempty(f) && return f
    if isreal(f)
        # Positive/negative test.
        bool = singleSignTest(f)[1]  # Returns TRUE if there is no sign change.
        if !bool
            cheb_error("CHEBFUN:SEPARABLEAPPROX:log:notSmooth",
                       "Sign change detected. Unable to represent the result.")
        end
    end
    return compose(f, mlog)
end

# Ports of exp.m, sin.m, cos.m, tan.m, tand.m, sinh.m, cosh.m, tanh.m, real.m,
# imag.m and conj.m of @separableApprox: compose with the function (MATLAB-exact
# elementary functions, see DESIGN.md pitfall 28).
for (fn, op) in ((:exp, :mexp), (:sin, :sin), (:cos, :cos), (:tan, :mtan), (:tand, :tand),
                 (:sinh, :msinh), (:cosh, :mcosh), (:tanh, :mtanh), (:real, :real),
                 (:imag, :imag), (:conj, :conj))
    @eval function Base.$fn(f::SeparableApprox)
        isempty(f) && return f
        return compose(f, $op)
    end
end

"""
    complex(A, B)
    complex(A)

Construct a complex SEPARABLEAPPROX `A + B*im` from real SEPARABLEAPPROX
objects with the same domain (port of @separableApprox/complex.m).
"""
function Base.complex(A::SeparableApprox, B)
    if !(B isa SeparableApprox)
        cheb_error("CHEBFUN:SEPARABLEAPPROX:complex:inputs", "Second input must be a CHEBFUN2.")
    elseif !isreal(A) || !isreal(B)
        cheb_error("CHEBFUN:SEPARABLEAPPROX:complex:notReal1", "Inputs must be real valued.")
    end
    return plus(A, times(im, B))
end
function Base.complex(A::SeparableApprox)
    if !isreal(A)
        cheb_error("CHEBFUN:SEPARABLEAPPROX:complex:notReal2", "Input must be real valued.")
    end
    # Make complex.
    return plus(A, 0 * im)
end
