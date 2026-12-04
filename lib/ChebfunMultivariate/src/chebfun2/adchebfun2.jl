# Port of @adchebfun2/adchebfun2.m: automatic differentiation for CHEBFUN2
# objects, used by chebop2 to find the coefficients of linear partial
# differential operators.  The field `jacobian` is a matrix (MATLAB cell
# array) whose (i, j) entry is the coefficient of the derivative
# d^(m-i)/dy^(m-i) d^(n-j)/dx^(n-j) (m x n = size of the matrix).

export adchebfun2

"""
    u = adchebfun2(f::ChebFun2)
    u = adchebfun2(args...)        (= adchebfun2(chebfun2(args...)))

Constructor of ADCHEBFUN2 objects (port of @adchebfun2/adchebfun2.m): the
function `u.func = f` with the jacobian `u.jacobian = {1}` (a 1 x 1 matrix).
`adchebfun2()` is the empty ADCHEBFUN2.
"""
function adchebfun2(varargin...)
    if isempty(varargin)
        return AdChebFun2()
    elseif varargin[1] isa ChebFun2
        V = AdChebFun2()
        V.func = varargin[1]   # Assign to the CHEBFUN2 field of V.
        V.jacobian = Any[1;;]
        return V
    else
        tempFunc = chebfun2(varargin...)
        return adchebfun2(tempFunc)
    end
end

"""isempty(f::AdChebFun2): true if the underlying CHEBFUN2 is empty."""
isempty(f::AdChebFun2) = isempty(f.func)

const _ADArg = Union{Number,SeparableApprox,AdChebFun2}

# A copy of f with new func and jacobian (value semantics).
function _ad_set(f::AdChebFun2, func, jac)
    h = copy(f)
    h.func = func
    h.jacobian = jac
    return h
end

# MATLAB num2cell(zeros(m, n)).
_ad_zeros(m, n) = Matrix{Any}(fill(0.0, m, n))

"""
    cos(f::AdChebFun2)

COS of an ADCHEBFUN2: `func = cos(f.func)`, `jacobian = -sin(f.func) *
jacobian`.  (MATLAB multiplies the CHEBFUN2 by the cell array, which fails;
here each entry of the jacobian is multiplied.)
"""
function cos(fin::AdChebFun2)
    c = uminus(sin(fin.func))
    return _ad_set(fin, cos(fin.func), Any[mtimes(c, J) for J in fin.jacobian])
end

"""
    sin(f::AdChebFun2)

SIN of an ADCHEBFUN2: `func = sin(f.func)`, `jacobian = cos(f.func) *
jacobian` (each entry multiplied, see `cos`).
"""
function sin(fin::AdChebFun2)
    c = cos(fin.func)
    return _ad_set(fin, sin(fin.func), Any[mtimes(c, J) for J in fin.jacobian])
end

"""
    diff(f::AdChebFun2)              (d/dy)
    diff(f, k)                       (k-th derivative in y)
    diff(f, [nx, ny])
    diff(f, k, dim)                  (dim = 1: y, dim = 2: x)

Derivative of an ADCHEBFUN2 (port of the DIFF method of @adchebfun2): the
jacobian is padded with zeros in front (top-left).
"""
function diff(f::AdChebFun2, varargin...)
    func = diff(f.func, varargin...)
    nargin = 1 + length(varargin)
    if nargin == 1       # Default.
        nx = 0
        ny = 1
    elseif nargin == 2
        order = varargin[1]
        if length(order) == 1   # DIFF in y is default.
            nx = 0
            ny = Int(order isa Number ? order : order[1])
        elseif length(order) == 2
            nx = Int(order[1])
            ny = Int(order[2])
        else
            cheb_error("CHEBFUN2:DIFF", "Undetermined direction of differentiation.")
        end
    else
        order = Int(varargin[1] isa Number ? varargin[1] : varargin[1][1])
        dim = varargin[2]
        if dim == 1
            nx = 0
            ny = order
        else
            nx = order
            ny = 0
        end
    end
    mA, nA = size(f.jacobian)
    newCell = _ad_zeros(mA + ny, nA + nx)
    newCell[end-mA+1:end, end-nA+1:end] = f.jacobian
    return _ad_set(f, func, newCell)
end

"""diffx(f::AdChebFun2, k = 1): k-th derivative in x."""
diffx(f::AdChebFun2, k = 1) = diff(f, k, 2)

"""diffy(f::AdChebFun2, k = 1): k-th derivative in y."""
diffy(f::AdChebFun2, k = 1) = diff(f, k, 1)

"""
    divergence(F::Vector{AdChebFun2})

`diff(F(1), 1, 2) + diff(F(2), 1, 1)` for the ADCHEBFUN2 array `F = [fx, fy]`
(e.g. from `gradient`).  For a single ADCHEBFUN2 `F(2)` does not exist (as
in MATLAB, an error is thrown).
"""
divergence(F::AbstractVector{AdChebFun2}) = plus(diff(F[1], 1, 2), diff(F[2], 1, 1))
function divergence(F::AdChebFun2)
    cheb_error("MATLAB:badsubscript",
               "Index exceeds the number of array elements. Index must not exceed 1.")
end

"""
    gradient(f::AdChebFun2)

The ADCHEBFUN2 array `[diff(f, 1, 2), diff(f, 1, 1)]` (a Vector).
"""
function gradient(f::AdChebFun2)
    fx = diff(f, 1, 2)   # DIFF in x-variable.
    fy = diff(f, 1, 1)   # DIFF in y-variable.
    return AdChebFun2[fx, fy]
end

"""lap(f::AdChebFun2): the Laplacian (same as `laplacian`)."""
lap(f::AdChebFun2) = laplacian(f)

"""laplacian(f::AdChebFun2): `diff(f, 2, 2) + diff(f, 2, 1)`."""
laplacian(f::AdChebFun2) = plus(diff(f, 2, 2), diff(f, 2, 1))

# ------------------------------------------------------------------ plus ----
"""
    plus(f, g)  /  f + g

Plus of ADCHEBFUN2 objects (port of the PLUS method of @adchebfun2): two
ADCHEBFUN2 objects add their jacobians (padded with zeros at the end to the
same size; as in MATLAB, the function of the result is that of f); an
ADCHEBFUN2 plus a CHEBFUN2 or a double only changes the function.
"""
function _ad_plus(f, g)
    if _c2v_isempty(f) || _c2v_isempty(g) ||
       (f isa AdChebFun2 && isempty(f)) || (g isa AdChebFun2 && isempty(g))
        return adchebfun2()
    end
    if !(f isa AdChebFun2)   # First argument was not an ADCHEBFUN2.
        return _ad_plus(g, f)
    end
    if g isa AdChebFun2      # ADCHEBFUN2 + ADCHEBFUN2.
        # (MATLAB computes h.func = f.func + g.func and then resets h = f
        # before assigning the jacobian, so the result keeps f.func; this is
        # reproduced.  Only the jacobian is used by chebop2.)
        func = f.func
        mA, nA = size(f.jacobian)
        mB, nB = size(g.jacobian)
        newA = _ad_zeros(max(mA, mB), max(nA, nB))
        newB = copy(newA)
        newA[1:mA, 1:nA] = f.jacobian
        newB[1:mB, 1:nB] = g.jacobian
        return _ad_set(f, func, reshape(Any[_ad_entryplus(a, b) for (a, b) in zip(newA, newB)],
                                        size(newA)))
    elseif g isa ChebFun2 || g isa Number
        h = copy(f)
        h.func = plus(f.func, g)
        return h
    else
        cheb_error("ADCHEBFUN2:plus:type", "Cannot add these two objects together.")
    end
end
plus(f::AdChebFun2, g) = _ad_plus(f, g)
plus(f::Number, g::AdChebFun2) = _ad_plus(f, g)
plus(f::AdChebFun2, g::AdChebFun2) = _ad_plus(f, g)
plus(f::AdChebFun2, g::SeparableApprox) = _ad_plus(f, g)
plus(f::SeparableApprox, g::AdChebFun2) = _ad_plus(f, g)

# plus of jacobian entries (numbers or CHEBFUN2 objects).
_ad_entryplus(a::Number, b::Number) = a + b
_ad_entryplus(a, b) = plus(a, b)

"""
    uminus(f::AdChebFun2)  /  -f

Negate the function and the jacobian.
"""
function uminus(f::AdChebFun2)
    return _ad_set(f, uminus(f.func), reshape(Any[_ad_entryuminus(J) for J in f.jacobian],
                                              size(f.jacobian)))
end
_ad_entryuminus(J::Number) = -J
_ad_entryuminus(J) = uminus(J)

"""uplus(f::AdChebFun2): f."""
uplus(f::AdChebFun2) = f

"""
    minus(f, g)  /  f - g

`plus(f, uminus(g))` for ADCHEBFUN2 objects.
"""
_ad_minus(f, g) = plus(f, g isa Number ? -g : uminus(g))
minus(f::AdChebFun2, g) = _ad_minus(f, g)
minus(f::Number, g::AdChebFun2) = _ad_minus(f, g)
minus(f::AdChebFun2, g::AdChebFun2) = _ad_minus(f, g)
minus(f::AdChebFun2, g::SeparableApprox) = _ad_minus(f, g)
minus(f::SeparableApprox, g::AdChebFun2) = _ad_minus(f, g)

# ---------------------------------------------------------------- mtimes ----
"""
    mtimes(f, g)  /  f * g

Multiplication of an ADCHEBFUN2 by a scalar (port of the MTIMES method of
@adchebfun2).  `*` between a CHEBFUN2 and an ADCHEBFUN2 is an error (use
`.*`).
"""
function _ad_mtimes(f, g)
    if (f isa Union{AdChebFun2,SeparableApprox} && isempty(f)) ||
       (g isa Union{AdChebFun2,SeparableApprox} && isempty(g))
        return adchebfun2()
    end
    if (f isa ChebFun2 && g isa AdChebFun2) || (f isa AdChebFun2 && g isa ChebFun2)
        cheb_error("ADCHEBFUN2:mtimes:InvalidOperation",
                   "Cannot use * between chebfun2 and adchebfun2.\nDid you mean .* ?")
    end
    if f isa Number          # DOUBLE * ADCHEBFUN2.
        h = copy(g)
        h.func = mtimes(f, vertcat(g.func))
        h.jacobian = reshape(Any[_ad_entrymtimes(J, f) for J in g.jacobian], size(g.jacobian))
        return h
    elseif g isa Number      # ADCHEFUN2 * DOUBLE.
        return _ad_mtimes(g, f)
    end
    cheb_error("ADCHEBFUN2:mtimes:InvalidOperation",
               "Can only multiply an adchebfun2 by a scalar.")
end
_ad_entrymtimes(J::Number, f::Number) = J * f
_ad_entrymtimes(J, f) = mtimes(J, f)
mtimes(f::AdChebFun2, g) = _ad_mtimes(f, g)
mtimes(f::Number, g::AdChebFun2) = _ad_mtimes(f, g)
mtimes(f::AdChebFun2, g::AdChebFun2) = _ad_mtimes(f, g)
mtimes(f::AdChebFun2, g::SeparableApprox) = _ad_mtimes(f, g)
mtimes(f::SeparableApprox, g::AdChebFun2) = _ad_mtimes(f, g)

"""
    mrdivide(f::AdChebFun2, c)  /  f / c

Division of an ADCHEBFUN2 by a scalar: `f * (1/c)`.
"""
function _ad_mrdivide(f, g)
    if g isa Number
        return mtimes(f, 1 / g)
    else
        cheb_error("ADCHEBFUN2:mrdivide:ADchebfun2", "Did you mean ./ ?")
    end
end
mrdivide(f::AdChebFun2, g::_ADArg) = _ad_mrdivide(f, g)
mrdivide(f::SeparableApprox, g::AdChebFun2) = _ad_mrdivide(f, g)
mrdivide(f::Number, g::AdChebFun2) = _ad_mrdivide(f, g)

# ----------------------------------------------------------------- times ----
"""
    times(f, g)  /  f .* g

Pointwise product of an ADCHEBFUN2 with a scalar or a CHEBFUN2 (the
jacobian entries are multiplied by the CHEBFUN2).
"""
function _ad_times(f, g)
    if (f isa Union{AdChebFun2,SeparableApprox} && isempty(f)) ||
       (g isa Union{AdChebFun2,SeparableApprox} && isempty(g))
        return chebfun2()
    end
    if f isa Number || g isa Number
        return mtimes(f, g)
    elseif f isa AdChebFun2 && g isa ChebFun2
        return _ad_times(g, f)
    elseif f isa ChebFun2 && g isa AdChebFun2
        h = copy(g)
        h.func = times(f, g.func)
        h.jacobian = reshape(Any[_ad_entrymtimes(J, f) for J in g.jacobian], size(g.jacobian))
        return h
    else
        cheb_error("ADCHEBFUN2:times",
                   "Can only multiply an adchebfun2 by a scalar or a chebfun2.")
    end
end
times(f::AdChebFun2, g) = _ad_times(f, g)
times(f::Number, g::AdChebFun2) = _ad_times(f, g)
times(f::AdChebFun2, g::AdChebFun2) = _ad_times(f, g)
times(f::AdChebFun2, g::SeparableApprox) = _ad_times(f, g)
times(f::SeparableApprox, g::AdChebFun2) = _ad_times(f, g)

# Julia operators.
+(f::AdChebFun2, g::_ADArg) = plus(f, g)
+(f::Union{Number,SeparableApprox}, g::AdChebFun2) = plus(f, g)
+(f::AdChebFun2) = uplus(f)
-(f::AdChebFun2, g::_ADArg) = minus(f, g)
-(f::Union{Number,SeparableApprox}, g::AdChebFun2) = minus(f, g)
-(f::AdChebFun2) = uminus(f)
*(f::AdChebFun2, g::_ADArg) = mtimes(f, g)
*(f::Union{Number,SeparableApprox}, g::AdChebFun2) = mtimes(f, g)
/(f::AdChebFun2, g::_ADArg) = mrdivide(f, g)

"""
    show(io, f::AdChebFun2)

Display an ADCHEBFUN2 (its function and the size of its jacobian).
"""
function show(io::IO, f::AdChebFun2)
    if isempty(f)
        print(io, "empty adchebfun2")
        return
    end
    println(io, "adchebfun2 with jacobian of size ", size(f.jacobian), " and func:")
    show(io, f.func)
end
show(io::IO, ::MIME"text/plain", f::AdChebFun2) = show(io, f)
