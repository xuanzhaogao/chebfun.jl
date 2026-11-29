# Ports of the basic @separableApprox methods: queries, evaluation, cdr,
# vscale, simplify, sampleTest, singleSignTest, subsref, get, ...
# (@chebfun2 wrappers of these methods call the @separableApprox versions.)

# --------------------------------------------------------------- queries -----
"""
    isempty(f::SeparableApprox)

True for an empty SEPARABLEAPPROX (port of @separableApprox/isempty.m).
"""
Base.isempty(f::SeparableApprox) = isempty(f.cols) && isempty(f.rows)

"""
    k = length(f)                     # rank of the representation
    m, n = length(f; nargout = 2)     # lengths of the row and column slices

Port of @separableApprox/length.m.  For an empty object `length(f)` is 0
(MATLAB returns []).
"""
function Base.length(F::SeparableApprox; nargout::Int = 1)
    # Empty check:
    if isempty(F)
        return nargout <= 1 ? 0 : (0, 0)
    end
    # Extract length of underlying objects.
    if nargout <= 1
        return length(F.pivotValues)
    else
        return length(F.rows), length(F.cols)
    end
end

"""
    size(f)  -> (Inf, Inf);   size(f, dim) -> Inf

Port of @separableApprox/size.m (the size of a SEPARABLEAPPROX does not
depend on f).
"""
Base.size(f::SeparableApprox) = (Inf, Inf)
function Base.size(f::SeparableApprox, dim::Integer)
    (dim == 1 || dim == 2) && return Inf
    cheb_error("CHEBFUN:SEPARABLEAPPROX:size:outputs", "Too many output arguments.")
end

"""
    domainCheck(f, g)

True if the domains of two SEPARABLEAPPROX objects are the same (port of
@separableApprox/domainCheck.m).
"""
function domainCheck(f::SeparableApprox, g::SeparableApprox)
    # Empty check:
    if isempty(f) && isempty(g)
        return true
    elseif xor(isempty(f), isempty(g))
        return false
    end
    # Call 1D domain check:
    return domainCheck(f.cols, g.cols) & domainCheck(f.rows, g.rows)
end

"""
    domainarea(f)

Area of the domain of f (port of @separableApprox/domainarea.m).
"""
function domainarea(f::SeparableApprox)
    isempty(f) && return 0.0
    dom = f.domain
    return (dom[2] - dom[1]) * (dom[4] - dom[3])
end

"""
    isreal(f::SeparableApprox)

Real-valued SEPARABLEAPPROX test (port of @separableApprox/isreal.m).
"""
function Base.isreal(f::SeparableApprox)
    isempty(f) && return true
    return isreal(f.pivotValues) && isreal(f.cols) && isreal(f.rows)
end

"""
    isequal(f, g)

Equality test for SEPARABLEAPPROX (port of @separableApprox/isequal.m).
"""
function Base.isequal(f::SeparableApprox, g::SeparableApprox)
    if isempty(f)
        return isempty(g)
    end
    return isequal(f.cols, g.cols) & isequal(f.rows, g.rows) &
           (f.pivotValues == g.pivotValues)
end

"""
    iszero(f::SeparableApprox)

Check if a SEPARABLEAPPROX is identically zero on its domain (port of
@separableApprox/iszero.m).
"""
function Base.iszero(f::SeparableApprox)
    # Get data:
    pivots = f.pivotValues
    cols = f.cols
    rows = f.rows

    # Trivial check: If all the pivots are zero, then the SEPARABLEAPPROX is
    # zero:
    if isempty(pivots) || norm(1 ./ pivots, Inf) == 0
        return true
    end

    # Quick check: Evaluate on a meshgrid. If the matrix is nonzero then the
    # SEPARABLEAPPROX is nonzero.
    dom = f.domain
    x = linspace(dom[1], dom[2], 10)
    y = linspace(dom[3], dom[4], 10)
    vals = fevalm(f, x, y)
    if mnorm(vals, Inf) > 0
        return false
    end

    # Slower check: A pivot may be positive, but the columns or rows may be
    # zero:
    rk = length(pivots)
    out_cols = falses(rk)
    out_rows = falses(rk)
    for j in 1:rk
        out_cols[j] = iszero(cols[:, j])
        out_rows[j] = iszero(rows[:, j])
    end
    return all(out_cols) || all(out_rows)
end

# --------------------------------------------------------------------- cdr ---
"""
    d = cdr(f)
    C, D, R = cdr(f; nargout = 3)

CDR decomposition of a SEPARABLEAPPROX (port of @separableApprox/cdr.m):
`f(x,y) = C(y,:) * D * R(x,:)'`, with D = diag(1 ./ pivotValues) (infinite
entries set to zero).  With one output, the vector of diagonal entries.
"""
function cdr(f::SeparableApprox; nargout::Int = 1)
    if isempty(f)
        return nargout <= 1 ? nothing : (nothing, nothing, nothing)
    end
    # Get the low rank representation for f.
    cols = f.cols
    rows = f.rows
    piv = f.pivotValues
    d = 1 ./ piv
    # Set infinite values to zero.
    d[abs.(d) .== Inf] .= 0
    if nargout <= 1
        return d
    end
    # CDR decomposition
    return cols, _sa_diagm(d), rows
end

# Numeric (MATLAB double) arguments.
const _SANum = Union{Number,AbstractArray{<:Number}}

# MATLAB A*B where A and B may be numeric arrays or CHEBFUN objects.
_sa_mtimes(A::Union{Number,AbstractArray{<:Number}}, B::Union{Number,AbstractArray{<:Number}}) = A * B
_sa_mtimes(A, B) = mtimes(A, B)

# MATLAB diag(d) of a vector: a full square matrix.
_sa_diagm(d::AbstractVector) = Matrix(Diagonal(d))
_sa_diagm(d::Number) = fill(d, 1, 1)

# Evaluate a column CHEBFUN at a vector of points: a length(x) x k Matrix.
_sa_fevalcols(c::ChebFun, x) = feval_mat(c, vec(collect(Float64, x)))
_sa_fevalcols(c::ChebFun, x::AbstractArray{<:Complex}) = feval_mat(c, vec(collect(x)))

_sa_iscolon(x) = x isa Colon || (x isa AbstractString && x == ":") || x === :(:)

# ------------------------------------------------------------------- feval ---
"""
    feval(f, x, y)        /   f(x, y)
    feval(f, z)           /   f(z)       (= f(real(z), imag(z)))
    feval(f, :, y)        /   f(:, y)    (a column CHEBFUN in y... see below)

Evaluate a SEPARABLEAPPROX at one or more points (port of
@separableApprox/feval.m).  `x`, `y` may be numbers, vectors (pointwise
evaluation) or matrices (meshgrid matrices are evaluated fast).  `f(:, y)`
returns a CHEBFUN in x (a row CHEBFUN) for the y-values `y`, `f(x, :)` a
column CHEBFUN in y.  `f(:, :)` returns f.
"""
function feval(f::SeparableApprox, x, y)
    # Empty check:
    if isempty(f)
        return Float64[]
    end

    # Get the low rank representation for f.
    cols, D, rows = cdr(f; nargout = 3)

    if _sa_iscolon(x) && _sa_iscolon(y)          # f(:, :)
        # Simply return the SEPARABLEAPPROX:
        return f
    elseif _sa_iscolon(x) && _sa_isnumericarg(y)  # f(:, y)
        # Make evaluation points a vector.
        y = vec(collect(y))
        # Evaluate (returns a column chebfun):
        out = mtimes(_sa_fevalcols(cols, y) * D, transpose(rows))
        # Simplify:
        return simplify(out, nothing, "globaltol")
    elseif _sa_isnumericarg(x) && _sa_iscolon(y)  # f(x, :)
        # Make evaluation points a vector.
        x = vec(collect(x))
        # Evaluate (returns a row chebfun):
        out = mtimes(mtimes(cols, D), transpose(_sa_fevalcols(rows, x)))
        # Simplify:
        return simplify(out, nothing, "globaltol")
    elseif _sa_isnumericarg(x) && _sa_isnumericarg(y)  # f(x, y)
        return _sa_fevalnum(f, cols, D, rows, x, y)
    else
        cheb_error("CHEBFUN:SEPARABLEAPPROX:feval:inputs",
                   "Unrecognized arguments for evaluation.")
    end
end

feval(f::SeparableApprox, z) = feval(f, real(z), imag(z))

function _sa_fevalnum(f, cols, D, rows, x, y)
    if x isa Number && y isa Number
        out = _sa_fevalcols(cols, [y]) * D * transpose(_sa_fevalcols(rows, [x]))
        return out[1]
    end
    if ndims(x) >= 3 && size(x) == size(y)
        # x and y are tensors. Call from CHEBFUN3.
        sizeX = size(x)
        out = _sa_fevalnum(f, cols, D, rows, vec(x), vec(y))
        ## RESHAPE FOR OUTPUT:
        return reshape(out, sizeX)
    end

    takeTranspose = false
    isrowx = x isa AbstractMatrix && size(x, 1) == 1
    # If the evaluation points are derived from meshgrid, then there is a
    # fast way to evaluate a separableApprox. Check for this property.
    if x isa AbstractMatrix && y isa AbstractMatrix && minimum(size(x)) > 1 &&
       size(x) == size(y)
        # Check to see if the input is a meshgrid:
        if maximum(abs.(x .- x[1:1, :])) <= 10 * eps() &&
           maximum(abs.(y .- y[:, 1:1])) <= 10 * eps()
            # This allows someone to do:
            # [xx,yy] = meshgrid(linspace(-1,1));
            # f(xx,yy)
            x = x[1:1, :]
            y = y[:, 1:1]
        elseif maximum(abs.(y .- y[1:1, :])) <= 10 * eps() &&
               maximum(abs.(x .- x[:, 1:1])) <= 10 * eps()
            # This allows someone to do:
            # [yy,xx] = meshgrid(linspace(-1,1));
            # f(xx,yy)
            x = x[:, 1:1]
            y = y[1:1, :]
            takeTranspose = true
        else
            # Evaluate at matrices, but they're not from meshgrid:
            m, n = size(x)
            Dcols = nothing
            out = nothing
            # Unroll the loop that is the longest
            if m > n
                for ii in 1:n
                    v = vec(sum(conj(_sa_fevalcols(cols, y[:, ii]) * D) .*
                                _sa_fevalcols(rows, x[:, ii]), dims = 2))
                    out === nothing && (out = zeros(eltype(v), m, n))
                    out = _sa_setcol(out, ii, v)
                end
            else
                for jj in 1:m
                    v = vec(sum(conj(_sa_fevalcols(cols, y[jj, :]) * D) .*
                                _sa_fevalcols(rows, x[jj, :]), dims = 2))
                    out === nothing && (out = zeros(eltype(v), m, n))
                    out = _sa_setrow(out, jj, v)
                end
            end
            return out
        end
    end

    # Evaluate:
    if !(x isa Number) && !(y isa Number) && _sa_isvector(x) && length(x) > 1 &&
       size(x) == size(y)
        # Determine whether inputs are pure vectors.
        out = (_sa_fevalcols(cols, y) .* _sa_fevalcols(rows, x)) * diag(D)
        if x isa AbstractMatrix
            # (MATLAB: a column, transposed for a row x.)
            return isrowx ? permutedims(out) : reshape(out, :, 1)
        end
        return out
    else
        out = _sa_fevalcols(cols, y) * D * transpose(_sa_fevalcols(rows, x))
    end
    # Take transpose:
    if takeTranspose
        out = transpose(out)
    end
    # (Julia convention: a vector of values for a scalar and a vector input.)
    if (x isa Number && y isa AbstractVector) || (y isa Number && x isa AbstractVector)
        return vec(out)
    end
    return Matrix(out)
end

_sa_isvector(x) = x isa AbstractVector || (x isa AbstractMatrix && (size(x, 1) == 1 || size(x, 2) == 1))

function _sa_setcol(out, j, v)
    if eltype(v) <: Complex && !(eltype(out) <: Complex)
        out = ComplexF64.(out)
    end
    out[:, j] = v
    return out
end
function _sa_setrow(out, j, v)
    if eltype(v) <: Complex && !(eltype(out) <: Complex)
        out = ComplexF64.(out)
    end
    out[j, :] = v
    return out
end

"""
    Z = fevalm(f, x, y)

Evaluate a SEPARABLEAPPROX on the tensor grid of the vectors `x` and `y`:
`Z` has size length(y) x length(x) (port of @separableApprox/fevalm.m).
"""
function fevalm(f::SeparableApprox, x, y)
    # Check for empty separableApprox object:
    isempty(f) && return Float64[]
    # Get the low rank representation for f.
    cols, D, rows = cdr(f; nargout = 3)
    # Evaluate individual columns:
    zCol = _sa_fevalcols(cols, vec(collect(y)))
    zRow = _sa_fevalcols(rows, vec(collect(x)))
    # Equivalent to
    # [xx, yy] = meshgrid( x(:), y(:))
    # out = feval(f, xx, yy)
    return zCol * D * transpose(zRow)
end

# ----------------------------------------------------------------- subsref ---
"""
    f(x, y), f(z), f(:, y), f(x, :), f(:, :), f(g), f(gx, gy)

Port of the "()" case of @separableApprox/subsref.m: evaluation (see
`feval`) and composition: `f(g)` with a CHEBFUN `g` with one column
(interpreted as f(real(g), imag(g))) or two columns, a CHEBFUN2 (real and
imaginary parts) or a CHEBFUN2V; `f(gx, gy)` with CHEBFUN or CHEBFUN2
objects.  `subsref(f, "{}", a, b, c, d)` restricts f to [a, b] x [c, d].
"""
function (f::SeparableApprox)(x)
    if x isa ChebFun
        # Composition F(X(t)):
        if size(x, 2) == 1
            # Interpret as F(real(X(t)), imag(X(t))):
            return compose(horzcat(real(x), imag(x)), f)
        elseif size(x, 2) == 2
            # Composition F([X(t), Y(t)]):
            return compose(horzcat(x[:, 1], x[:, 2]), f)
        else
            cheb_error("CHEBFUN:CHEBFUN2:subsref:ChebfunSize",
                       "Can compose only with a CHEBFUN with values in C or R^2.")
        end
    elseif x isa SeparableApprox || _sa_iscomposable(x)
        # Composition F(X) where X is a CHEBFUN2, CHEBFUN3, DISKFUN or
        # SPHEREFUN, interpreted as F(real(X), imag(X)), regardless whether X
        # is real or complex.  Or F(CHEBFUN2V), F(CHEBFUN3V), F(DISKFUNV).
        return compose(x, f)
    elseif x isa ChebFun2v
        return compose(x, f)
    else
        # We have f(z):
        if isreal(f) && all(isreal, x)
            # The input of the function should be two real variables:
            cheb_error("SEPARABLEAPPROX:SUBSREF:REAL",
                       "Object is a function of two real variables.")
        else
            # We have f(x+1i*y):
            return feval(f, real(x), imag(x))
        end
    end
end

function (f::SeparableApprox)(x, y)
    # Two inputs x and y:
    if _sa_iscolon(y) && _sa_iscolon(x)
        return f
    elseif _sa_iscolon(y) && _sa_isnumericarg(x)
        return feval(f, x, :)
    elseif _sa_iscolon(x) && _sa_isnumericarg(y)
        return feval(f, :, y)
    elseif _sa_isnumericarg(x) && _sa_isnumericarg(y)
        return feval(f, x, y)
    # If x, y are CHEBFUN, CHEBFUN2 or CHEBFUN3, concatenate (also checks
    # that domains are compatible) and call compose.
    elseif x isa ChebFun && y isa ChebFun
        return compose(horzcat(x, y), f)
    elseif x isa ChebFun2 && y isa ChebFun2
        return compose(vertcat(x, y), f)
    elseif _sa_iscomposable(x) && _sa_iscomposable(y)
        return compose(vertcat(x, y), f)
    else
        cheb_error("CHEBFUN:SEPARABLEAPPROX:subsref:nonnumeric",
                   "Cannot evaluate chebfun2 for these inputs type.")
    end
end

"""
    subsref(f, index::MStruct)

Port of @separableApprox/subsref.m for a MATLAB substruct `index` (fields
`type` and `subs`), or a vector of them.
"""
subsref(f::SeparableApprox, index::MStruct) = subsref(f, [index])
function subsref(f::SeparableApprox, index::AbstractVector)
    out = subsref(f, String(index[1].type), _sa_subslist(index[1].subs)...)
    if length(index) > 1
        # Recurse on SUBSREF():
        return out isa SeparableApprox ? subsref(out, index[2:end]) :
               _subsref_chain(out, index[2:end])
    end
    return out
end
_sa_subslist(s::AbstractVector) = Tuple(s)
_sa_subslist(s::Tuple) = s
_sa_subslist(s) = (s,)

# Other objects that a SEPARABLEAPPROX can be composed with (CHEBFUN3,
# DISKFUNV, ...): their components may add methods.
_sa_iscomposable(x) = false

"""
    subsref(f, "()", x, y), subsref(f, ".", prop), subsref(f, "{}", a, b, c, d)

Port of @separableApprox/subsref.m.
"""
function subsref(f::SeparableApprox, typ::AbstractString, subs...)
    if typ == "()"
        return f(subs...)
    elseif typ == "."
        return get(f, subs[1])
    elseif typ == "{}"
        if length(subs) == 4
            return restrict(f, [subs...])
        else
            cheb_error("CHEBFUN:SEPARABLEAPPROX:subsref:dimensions",
                       "Index exceeds chebfun dimensions.")
        end
    else
        cheb_error("CHEBFUN:SEPARABLEAPPROX:subsref:unexpectedType",
                   "??? Unexpected index.type of $typ")
    end
end

"""
    lastindex(f, k)

Port of @separableApprox/end.m: `end` in the x (k = 1) or y (k = 2) index.
"""
function Base.lastindex(f::SeparableApprox, k::Integer)
    dom = f.domain
    if k == 1
        # 'end' of the x domain.
        return dom[2]
    elseif k == 2
        # 'end' of the y domain.
        return dom[4]
    end
    cheb_error("CHEBFUN:separableApprox:end:ngt2", "Index exceeds separableApprox dimensions.")
end

# f[x, y] is the same as f(x, y) (and supports `end`).
Base.getindex(f::SeparableApprox, x, y) = f(x, y)

# -------------------------------------------------------------------- get ----
"""
    get(f::ChebFun2, prop)

GET method for the CHEBFUN2 class (port of @chebfun2/get.m).  Valid
properties: "domain", "cols", "rows", "pivotValues", "pivotLocations".
"""
function get(f::ChebFun2, propName)
    p = String(propName)
    if p == "domain"
        return f.domain
    elseif p == "cols"
        return f.cols
    elseif p == "rows"
        return f.rows
    elseif p == "pivotValues"
        return f.pivotValues
    elseif p == "pivotLocations"
        return f.pivotLocations
    else
        cheb_error("CHEBFUN:CHEBFUN2:get:propName", "$p is not a valid CHEBFUN2 property.")
    end
end

# ------------------------------------------------------------------ vscale ---
"""
    vscale(f::SeparableApprox)

Vertical scale of a SEPARABLEAPPROX as determined by evaluating on a coarse
tensor-product grid (port of @separableApprox/vscale.m).
"""
function vscale(f::SeparableApprox)
    # If f is an empty SEPARABLEAPPROX, VSCL = 0:
    isempty(f) && return 0.0
    # Get the degree of the SEPARABLEAPPROX:
    m, n = length(f; nargout = 2)
    # If F is of low degree, then oversample:
    m = min(max(m, 9), 2000)
    n = min(max(n, 9), 2000) # cannot afford to go over 2000x2000.
    # Calculate values on a tensor grid:
    vals = sample(f, m, n)
    # Take the absolute maximum:
    return maximum(abs, vals)
end

# ---------------------------------------------------------------- simplify ---
"""
    simplify(f)
    simplify(f, tol)
    simplify(f, "rank")
    simplify(f, tol, "rank")

Simplify a SEPARABLEAPPROX (port of @separableApprox/simplify.m): compress
the column and row slices (not the rank) with the relative tolerance TOL
(default the chebfun default), or with "rank", compress the rank via the
SVD (to singular values above TOL, default chebfun2eps).
"""
function simplify(f::SeparableApprox, tol = nothing, rank_flag = nothing)
    simplifyRank = false   # do not simplify the rank by default.
    if rank_flag === nothing
        if _sa_streq(tol, "rank")
            simplifyRank = true
            pref = chebfunpref()
            tol = pref.cheb2Prefs.chebfun2eps
        end
    end
    if rank_flag !== nothing && _sa_streq(rank_flag, "rank")
        simplifyRank = true
    end

    f = copy(f)
    if !simplifyRank
        # Note that we do not simplify the rank here because that would require
        # calling the SVD, which is expensive.
        # Simplify the column and row slices.
        f.cols = simplify(f.cols, tol, "globaltol")
        f.rows = simplify(f.rows, tol, "globaltol")
        # Ensure the left and right limits match the endpoints:
        f.cols = resetPointValues(f.cols)
        f.rows = resetPointValues(f.rows)
    else
        # To simplify the rank we must call the SVD:
        U, S, V = svd(f; nargout = 3)
        s = diag(S)
        idx = findlast(s .> tol)
        idx === nothing && (idx = 0)
        f.cols = U[:, 1:idx]
        # [TODO]: Pivot locations have very little meaning after this
        # compression step. We do not update them. Should we?
        f.pivotValues = 1 ./ s[1:idx]
        f.rows = V[:, 1:idx]
    end
    return f
end

# -------------------------------------------------------------- sampleTest ---
"""
    pass = sampleTest(f, sampleOP, tol, flag = false)

Test an evaluation of the input OP against a SEPARABLEAPPROX at Halton points
of the domain (port of @separableApprox/sampleTest.m).  If FLAG is true, the
op is evaluated point by point (unvectorized).
"""
function sampleTest(f::SeparableApprox, @nospecialize(sampleOP::Union{Function,SeparableApprox}), tol, flag = false)
    domain = f.domain
    if !flag
        # Sample at lots of points if the op is vectorized.
        n = 100
        xeval, yeval = _sa_halton(n, domain)
        # Evaluate the op:
        vOp = _sa_fevalop(sampleOP, xeval, yeval)
    else
        # sample on less points if the op is unvectorized.
        n = 20
        xeval, yeval = _sa_halton(n, domain)
        # Evaluate the op:
        vOp = [_sa_evalscalar(sampleOP, xeval[jj], yeval[jj]) for jj in eachindex(xeval)]
    end
    # Evaluate the SEPARABLEAPPROX:
    vFun = feval(f, xeval, yeval)
    # If the TECHS evaluation differs from the op evaluation, SAMPLETEST failed:
    return !(maximum(abs.(vec(vOp) .- vec(vFun))) > 100 * tol)
end

# Halton sequences are sequences used to generate points in space, which
# are deterministic and of low discrepancy. They appear to be random for
# many purposes.  (Adapted from Grady Wright's code 22nd May 2014.)
function _sa_halton(numpts, domain)
    # generate Halton sequences on [0,1]^2:
    ndims = 2
    p = [2, 3, 5, 7, 11, 13]
    H = zeros(numpts, ndims)
    for k in 1:ndims
        N = p[k]
        v1 = [0.0]
        v2 = collect(0.0:N-1)
        lv1 = 1
        while lv1 <= numpts
            v2 = v2[1:max(2, min(N, ceil(Int, (numpts + 1) / lv1)))] ./ N
            x1, x2 = _sa_meshgrid(v2, v1)
            v1 = vec(x1 .+ x2)
            lv1 = length(v1)
        end
        H[:, k] = v1[2:numpts+1]
    end
    # scale [0,1]^2 to the domain of the separableApprox.
    x = H[:, 1]
    x = (domain[2] - domain[1]) .* x .+ domain[1]
    y = H[:, 2]
    y = (domain[4] - domain[3]) .* y .+ domain[3]
    return x, y
end

# ---------------------------------------------------------- singleSignTest ---
"""
    out, wzero = singleSignTest(F)

Heuristic check to see if F changes sign (port of
@separableApprox/singleSignTest.m): `out` is true if the values of F on a
tensor grid are of the same sign, `wzero` is true if an exact zero was found.
"""
function singleSignTest(F::SeparableApprox)
    tol = chebfun2eps()
    out = false                  # Assume false
    # Evaluate on a grid:
    X = vec(sample(F))
    vs = vscale(F)
    if all(X .>= -tol * vs)       # If all values are nonnegative
        out = true
    elseif all(X .<= tol * vs)    # If all values are not positive
        out = true
    end
    wzero = any(X .== 0)          # Any exact zeros on the grid?
    return out, wzero
end

# ------------------------------------------------------------------ pivots ---
"""
    p = pivots(f)
    p = pivots(f, "normalize")

Pivot values of a SEPARABLEAPPROX (port of @separableApprox/pivots.m).  With
"normalize" (or "normalise"), the pivots are scaled so that the columns and
rows have unit 2-norm.
"""
function pivots(f::SeparableApprox, str = nothing)
    # Get the pivot values:
    p = f.pivotValues
    if str !== nothing
        if _sa_streq(str, ("normalise", "normalize"))
            cscl = norm(f.cols)
            rscl = norm(f.rows)
            # Normalized pivots:
            p = p .* vec([cscl;]) .* vec([rscl;])
        else
            cheb_error("CHEBFUN:SEPARABLEAPPROX:pivots:badInputs",
                       "Unrecognised second argument.")
        end
    end
    # Make column vector:
    return vec(collect(p))
end

# ------------------------------------------------------------ transposes -----
"""
    transpose(f::SeparableApprox)

Non-conjugate transpose: swaps x and y (port of
@separableApprox/transpose.m).
"""
function Base.transpose(f::SeparableApprox)
    isempty(f) && return f
    f = copy(f)
    # Swap columns and rows.
    temp = f.cols
    f.cols = f.rows
    f.rows = temp
    # Adjust the domain
    f.domain = vcat(f.domain[3:4], f.domain[1:2])
    return f
end

"""
    ctranspose(f) / f'

Complex conjugate transpose of a SEPARABLEAPPROX (port of
@separableApprox/ctranspose.m).
"""
ctranspose(f::SeparableApprox) = transpose(conj(f))
Base.adjoint(f::SeparableApprox) = ctranspose(f)

"""Unary minus for a SEPARABLEAPPROX (port of @separableApprox/uminus.m)."""
function uminus(F::SeparableApprox)
    F = copy(F)
    F.pivotValues = -F.pivotValues
    return F
end
Base.:-(F::SeparableApprox) = uminus(F)

"""Unary plus for a SEPARABLEAPPROX (port of @separableApprox/uplus.m)."""
uplus(f::SeparableApprox) = f
Base.:+(f::SeparableApprox) = f

"""
    horzcat(...)

Horizontal concatenation of SEPARABLEAPPROX objects is not supported (port
of @separableApprox/horzcat.m).
"""
horzcat(f::SeparableApprox, args...) =
    cheb_error("CHEBFUN:SEPARABLEAPPROX:horzcat:notSupported",
               "Horizontal concatenation of SEPARABLEAPPROX objects is not supported.")
Base.hcat(f::SeparableApprox, args...) = horzcat(f, args...)

"""
    mesh(f)

MESH is not supported for SEPARABLEAPPROX objects (port of
@separableApprox/mesh.m).
"""
mesh(f::SeparableApprox, args...) =
    cheb_error("CHEBFUN:SEPARABLEAPPROX:mesh:noSupport",
               "MESH for SEPARABLEAPPROX objects is not supported.")

# ------------------------------------------------------- normalizations ------
"""
    F = normalizeRowsAndCols(F, p = 2)

Normalize the rows and columns of a SEPARABLEAPPROX (port of
@separableApprox/normalizeRowsAndCols.m).
"""
function normalizeRowsAndCols(F::SeparableApprox, p = 2)
    # Initialise:
    numCols = numColumns(F.cols)
    colNorms = zeros(1, numCols)
    rowNorms = zeros(1, numCols)
    # Compute norms of each column and row:
    for k in 1:numCols
        colNorms[k] = norm(F.cols[:, k], p)
        rowNorms[k] = norm(F.rows[:, k], p)
    end
    F = copy(F)
    # Scale rows and cols:
    F.cols = rdivide(F.cols, colNorms)
    F.rows = rdivide(F.rows, rowNorms)
    # Update pivotValues:
    F.pivotValues = vec(permutedims(F.pivotValues) ./ colNorms ./ rowNorms)
    return F
end

"""
    F = normalizePivots(F)

Scale rows and cols of a SEPARABLEAPPROX so that all pivots are 1
(port of @separableApprox/normalizePivots.m).
"""
function normalizePivots(F::SeparableApprox)
    F = normalizeRowsAndCols(F)
    d = permutedims(F.pivotValues)
    s = sign.(d)
    sqrtp = sqrt.(abs.(d))
    F = copy(F)
    F.cols = rdivide(F.cols, s .* sqrtp)
    F.rows = rdivide(F.rows, sqrtp)
    F.pivotValues = ones(length(d))
    return F
end
