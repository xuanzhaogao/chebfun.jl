# Port of @ballfun/feval.m, fevalm.m, subsref.m, sample.m, get.m, size.m,
# vscale.m, isempty.m, disp.m and display.m.

# ------------------------------------------------------------ cart2sph ------
# MATLAB [az, elev, r] = cart2sph(x, y, z) (from its documented formulas:
# az = atan2(y, x), elev = atan2(z, hypot(x, y)), r = hypot(hypot(x, y), z)).
function _ballfun_cart2sph(x::Real, y::Real, z::Real)
    hypotxy = hypot(x, y)
    r = hypot(hypotxy, z)
    elev = atan(z, hypotxy)
    az = atan(y, x)
    return az, elev, r
end

# Size of a MATLAB array argument as a 3-tuple.
_ballfun_size3(x::Number) = (1, 1, 1)
_ballfun_size3(x::AbstractArray) = (size(x, 1), size(x, 2), size(x, 3))
_ballfun_isnum(x) = x isa Number || x isa AbstractArray{<:Number}

# ------------------------------------------------------------------- feval ---
"""
    feval(f, X, Y, Z)
    feval(f, R, LAM, TH, "spherical")

Evaluate a BALLFUN at one or more points (port of @ballfun/feval.m).

`feval(f, X, Y, Z)` evaluates a BALLFUN F at a point (X,Y,Z) in Cartesian
coordinates, where X, Y and Z are numbers or arrays of the same size.

`feval(f, R, LAM, TH, "spherical")` evaluates a BALLFUN F in spherical
coordinates (R,LAM,TH).  Here R, LAM and TH represent the radius, azimuthal
and polar angles (in radians) and must be points in the unit ball.

Scalar inputs give a number; array inputs an array of the size of R.

See also `fevalm`.
"""
function feval(f::BallFun, varargin...)
    # Empty check:
    if isempty(f)
        return Float64[]
    end

    # Figure out if Cartesian or polar coordinates should be used.
    # Search for user-supplied 'spherical' flag in arguments:
    isPolar = any(a -> _ballfun_streq(a, "polar"), varargin) ||
              any(a -> _ballfun_streq(a, "spherical"), varargin)
    if !isPolar
        X = varargin[1]
        Y = varargin[2]
        Z = varargin[3]
        if !(_ballfun_isnum(X) && _ballfun_isnum(Y) && _ballfun_isnum(Z))
            cheb_error("CHEBFUN:BALLFUN:feval:inputs", "Unrecognized arguments for evaluation.")
        end
        if _ballfun_size3(X) != _ballfun_size3(Y) || _ballfun_size3(X) != _ballfun_size3(Z)
            cheb_error("CHEBFUN:BALLFUN:feval:inputdim",
                       "Evaluation points should all be the same dimension")
        end
        if X isa Number && Y isa Number && Z isa Number
            Lam, Th, R = _ballfun_cart2sph(X, Y, Z)
            Th = pi / 2 - Th
        else
            S = [_ballfun_cart2sph(x, y, z) for (x, y, z) in zip(X, Y, Z)]
            Lam = reshape([s[1] for s in S], size(X))
            Th = reshape([pi / 2 - s[2] for s in S], size(X))
            R = reshape([s[3] for s in S], size(X))
        end
        if any(r -> r > 1 + 1e-8, R) # Check for points off ball
            cheb_error("CHEBFUN:BALLFUN:FEVAL:pointsNotOnDisk",
                       "The specified points to evaluate the function do not " *
                       "lie sufficiently close to the unit ball.")
        end
        out = feval(f, R, Lam, Th, "spherical")
    else
        R = varargin[1]
        Lam = varargin[2]
        Th = varargin[3]
        if _ballfun_isnum(R) && _ballfun_isnum(Lam) && _ballfun_isnum(Th)
            if _ballfun_size3(R) == _ballfun_size3(Lam) && _ballfun_size3(R) == _ballfun_size3(Th)
                if R isa Number || length(R) == 1
                    out = fevalm(f, R, Lam, Th)
                    out = (R isa Number && Lam isa Number && Th isa Number) ? out[1] :
                          reshape(out, size(R))
                else
                    out = _ballfun_feval_tensor(f, R, Lam, Th)
                end
            else
                cheb_error("CHEBFUN:BALLFUN:feval:inputdim",
                           "Evaluation points should all be the same dimension")
            end
        else
            cheb_error("CHEBFUN:BALLFUN:feval:inputs",
                       "Unrecognized arguments for evaluation.")
        end
    end

    # Return real values if the function is real
    if f.isReal
        out = out isa Number ? real(out) : real.(out)
    end
    return out
end

# Evaluation at arrays of points (the ndgrid tests of feval.m).
function _ballfun_feval_tensor(f::BallFun, R0, Lam0, Th0)
    m, n, p = _ballfun_size3(R0)
    R = reshape(R0, m, n, p)
    Lam = reshape(Lam0, m, n, p)
    Th = reshape(Th0, m, n, p)

    # If the evaluation points are derived from ndgrid, then there is a fast
    # way to evaluate a BALLFUN.  Check for this property.  (Test k: each
    # variable depends only on one index, as for the ndgrid of 3 vectors.)
    dep(A, d) = d == 1 ? all(A .== A[:, 1:1, 1:1]) : d == 2 ? all(A .== A[1:1, :, 1:1]) :
                all(A .== A[1:1, 1:1, :])
    # This is the most common ndgrid input to BALLFUN, but not the only one.
    ndgrid_test1 = dep(R, 1) && dep(Lam, 2) && dep(Th, 3)
    # Test 2:
    ndgrid_test2 = dep(R, 1) && dep(Lam, 3) && dep(Th, 2)
    # Test 3:
    ndgrid_test3 = dep(R, 2) && dep(Lam, 3) && dep(Th, 1)
    # Test 4:
    ndgrid_test4 = dep(R, 2) && dep(Th, 3) && dep(Lam, 1)
    # Test 5:
    ndgrid_test5 = dep(R, 3) && dep(Th, 2) && dep(Lam, 1)
    # Test 6:
    ndgrid_test6 = dep(R, 3) && dep(Lam, 2) && dep(Th, 1)

    # Relate to fevalm code for efficiency:
    if ndgrid_test1
        # [R, Lam, Th] = ndgrid( r, lam, th):
        out = fevalm(f, R[:, 1, 1], vec(Lam[1, :, 1]), vec(Th[1, 1, :]))
    elseif ndgrid_test2
        # [R, Th, Lam] = ndgrid( r, th, lam):
        out = fevalm(f, R[:, 1, 1], vec(Lam[1, 1, :]), vec(Th[1, :, 1]))
        out = permutedims(out, (1, 3, 2))
    elseif ndgrid_test3
        # [Th, R, Lam] = ndgrid( th, r, lam):
        out = fevalm(f, vec(R[1, :, 1]), vec(Lam[1, 1, :]), Th[:, 1, 1])
        out = permutedims(out, (3, 1, 2))
    elseif ndgrid_test4
        # [Lam, R, Th] = ndgrid( lam, r, th);
        out = fevalm(f, vec(R[1, :, 1]), Lam[:, 1, 1], vec(Th[1, 1, :]))
        out = permutedims(out, (2, 1, 3))
    elseif ndgrid_test5
        # [Lam, Th, R] = ndgrid( lam, th, r);
        out = fevalm(f, vec(R[1, 1, :]), Lam[:, 1, 1], vec(Th[1, :, 1]))
        out = permutedims(out, (2, 3, 1))
    elseif ndgrid_test6
        # [Th, Lam, R] = ndgrid( th, lam, r);
        out = fevalm(f, vec(R[1, 1, :]), vec(Lam[1, :, 1]), Th[:, 1, 1])
        out = permutedims(out, (3, 2, 1))
    else
        # Evaluate at tensors, but didn't pass the ndgrid test.
        vals = [feval(f, R[i1, j1, k1], Lam[i1, j1, k1], Th[i1, j1, k1], "spherical")
                for i1 in 1:m, j1 in 1:n, k1 in 1:p]
        out = narrowreal(_tofloatarr(vals))
    end
    return reshape(out, size(R0))
end

# ------------------------------------------------------------------ fevalm ---
"""
    Z = fevalm(f, R, LAM, TH)

Evaluate a BALLFUN in spherical coordinates (port of @ballfun/fevalm.m).

Returns an array of values Z of size length(R) x length(LAM) x length(TH).
(R,LAM,TH) are the spherical coordinates for the evaluation points in the
ball, with 0 <= R <= 1, -pi <= LAM <= pi the azimuthal angle and
0 <= TH <= pi the elevation (polar) angle (both measured in radians).  R, LAM
and TH should be vectors of numbers.  This is equivalent to making an ndgrid
of the vectors R, LAM and TH and then using FEVAL to evaluate at that grid.

See also `feval`.
"""
function fevalm(f::BallFun, r, lam, th)
    # Empty check:
    if isempty(f)
        return zeros(0, 0, 0)
    end

    F = f.coeffs
    m, n, p = size(f)

    # Get the size of the lists
    Nr = length(r)
    Nlam = length(lam)
    Nth = length(th)

    # Transform the lists to vectors
    r = Float64.(vec(collect(r)))
    lam = Float64.(vec(collect(lam)))
    th = Float64.(vec(collect(th)))

    # Evaluate f at the points r
    F1 = reshape(F, m, n * p)
    G = reshape(_ballfun_clenshaw_vec(r, F1), Nr, n, p)
    G = permutedims(G, (2, 1, 3))
    G = reshape(G, n, Nr * p)

    # Permute G to evaluate f at lambda
    H = reshape(_ballfun_horner_vec_cmplx(lam ./ pi, G), Nlam, Nr, p)
    H = permutedims(H, (3, 2, 1))
    H = reshape(H, p, Nr * Nlam)

    # Evaluate H at theta
    vals = reshape(_ballfun_horner_vec_cmplx(th ./ pi, H), Nth, Nr, Nlam)

    # Permute H to get the array of values r x lambda x theta
    vals = permutedims(vals, (2, 3, 1))

    # Return real values if the function is real
    if f.isReal
        vals = real.(vals)
    end
    return vals
end

# Pulled from chebtech/clenshaw: Clenshaw scheme for array-valued functions
# (columns of c), at the points x.
function _ballfun_clenshaw_vec(x::AbstractVector, c::AbstractMatrix)
    Nx = length(x)
    nc = size(c, 2)
    T = promote_type(eltype(c), Float64)
    y = Matrix{T}(undef, Nx, nc)
    n = size(c, 1) - 1
    for j in 1:nc, i in 1:Nx
        xi = 2 * x[i]
        bk1 = zero(T)
        bk2 = zero(T)
        for k in (n+1):-2:3
            bk2 = c[k, j] + xi * bk1 - bk2
            bk1 = c[k-1, j] + xi * bk2 - bk1
        end
        if mod(n, 2) == 1
            bk1, bk2 = c[2, j] + xi * bk1 - bk2, bk1
        end
        y[i, j] = c[1, j] + 0.5 * xi * bk1 - bk2
    end
    return y
end

# Pulled from trigtech/horner: vectorized version of Horner's scheme for
# evaluating multiple polynomials of the same degree at the same locations.
function _ballfun_horner_vec_cmplx(x::AbstractVector, c::AbstractMatrix)
    nValsX = length(x)
    N = size(c, 1)
    numCols = size(c, 2)
    # Just return the constant term.
    if N == 1
        return repeat(c[N:N, :], nValsX, 1)
    end

    q = Matrix{ComplexF64}(undef, nValsX, numCols)
    for i in 1:nValsX
        xi = x[i]
        z = exp(im * pi * xi) # Use complex exponential
        if mod(N, 2) == 1
            w = exp(-im * pi * (N - 1) / 2 * xi)
            for j in 1:numCols
                qq = ComplexF64(c[N, j])
                for jj in N-1:-1:2
                    qq = c[jj, j] + z * qq
                end
                q[i, j] = w * (c[1, j] + z * qq)
            end
        else
            w = exp(-im * pi * (N / 2 - 1) * xi)
            cs = cos(N / 2 * pi * xi)
            for j in 1:numCols
                qq = ComplexF64(c[N, j])
                for jj in N-1:-1:2
                    qq = c[jj, j] + z * qq
                end
                q[i, j] = w * qq + cs * c[1, j]
            end
        end
    end
    return q
end

# ------------------------------------------------------------------ subsref ---
"""
    f(X, Y, Z)                    values at the points (X, Y, Z) (Cartesian)
    f(X, Y, Z, "cart")
    f(R, L, TH, "spherical")      values at spherical coordinates
    f(C, :, :), f(:, C, :), f(:, :, C)   slices x = C, y = C, z = C (DISKFUN)
    f(R, :, :, "spherical")       f at the radius R (a SPHEREFUN)
    f(:, :, :)                    f itself

Port of the "()" case of @ballfun/subsref.m.  `f.prop` gives the fields
(see `get`).
"""
function (f::BallFun)(x, y, z)
    # FEVAL / COMPOSE
    if _ballfun_isnum(x) && _ballfun_isnum(y) && _ballfun_isnum(z)
        return feval(f, x, y, z)
    elseif _ballfun_isnum(x) && y isa Colon && z isa Colon
        return diskfun(f, "x", x)
    elseif x isa Colon && _ballfun_isnum(y) && z isa Colon
        return diskfun(f, "y", y)
    elseif x isa Colon && y isa Colon && _ballfun_isnum(z)
        return diskfun(f, "z", z)
    elseif x isa Colon && y isa Colon && z isa Colon
        return f
    else
        # Don't know what to do.
        cheb_error("CHEBFUN:BALLFUN:subsref:inputs3", "Unrecognized inputs.")
    end
end

function (f::BallFun)(x, y, z, flag)
    if _ballfun_streqi(flag, "cart")
        return feval(f, x, y, z)
    elseif _ballfun_streqi(flag, "spherical") || _ballfun_streqi(flag, "polar")
        r = x
        lam = y
        th = z
        if _ballfun_isnum(r) && _ballfun_isnum(lam) && _ballfun_isnum(th)
            # Evaluate at spherical coordinates
            return feval(f, r, lam, th, "spherical")
        elseif _ballfun_isnum(r) && lam isa Colon && th isa Colon
            # Evaluate at the boundary and return a spherefun
            return spherefun(f, r)
        end
        return nothing
    else
        # Don't know what to do.
        cheb_error("CHEBFUN:BALLFUN:subsref:inputs", "Unrecognized inputs.")
    end
end

"""
    subsref(f::BallFun, "{}", ...)

The "{}" syntax is reserved for restricting the domain of a ballfun; this
functionality is not available in Ballfun (port of @ballfun/subsref.m).
"""
function subsref(f::BallFun, type::AbstractString, args...)
    if type == "()"
        return f(args...)
    elseif type == "."
        return get(f, args[1])
    elseif type == "{}"
        # RESTRICT
        cheb_error("CHEBFUN:BALLFUN:subsref:restrict",
                   "This syntax is reserved for restricting" *
                   "the domain of a ballfun. This functionality" *
                   "is not available in Ballfun.")
    end
    cheb_error("CHEBFUN:BALLFUN:subsref:inputs", "Unrecognized inputs.")
end

subsref(f::Union{BallFun,BallFunv}, index::MStruct) = subsref(f, [index])

_ballfun_subsref_args(ind) = ind.type == "." ? (ind.subs,) :
    map(s -> _subsref_iscolon(s) ? Colon() : s, _subsref_subs(ind.subs))

function subsref(f::BallFun, index::AbstractVector)
    isempty(index) && return f
    ind = first(index)
    out = subsref(f, String(ind.type), _ballfun_subsref_args(ind)...)
    # Only the property branch of @ballfun/subsref.m recurses.
    ind.type != "." && return out
    # BallFun stores the domain as a vector, but MATLAB indexes it as a row.
    String(ind.subs) == "domain" && (out = rowmat(out))
    return _ballfun_subsref_chain(out, index[2:end])
end

function _ballfun_subsref_chain(out, index)
    isempty(index) && return out
    if applicable(subsref, out, index)
        return subsref(out, index)
    end
    ind = first(index)
    rest = index[2:end]
    iscell = out isa AbstractArray{BallFun}
    if ind.type == "()" || (ind.type == "{}" && iscell)
        subscripts = _ballfun_subsref_args(ind)
        args = map(enumerate(subscripts)) do (k, s)
            # A scalar false mask selects a 0-by-0 array.
            length(subscripts) == 1 && s === false && return falses(0, 0)
            _ballfun_array_subscript(s, k)
        end
        selected = try
            if ind.type == "()" && isempty(args) && out isa Union{AbstractArray,Number}
                out
            elseif out isa AbstractArray || out isa Number
                array = iscell && out isa AbstractVector ? rowmat(out) : out
                _ballfun_array_index(array isa Number ? fill(array, 1, 1) : array, args, iscell)
            else
                getindex(out, args...)
            end
        catch err
            err isa BoundsError || rethrow()
            cheb_error("MATLAB:badsubscript", "Index exceeds the number of array elements.")
        end
        if ind.type == "{}"
            if length(selected) != 1 && !isempty(rest)
                cheb_error("MATLAB:index:expected_one_output_from_intermediate_indexing",
                           "Intermediate brace '{}' indexing produced a comma-separated list with " *
                           "$(length(selected)) values, but it must produce a single value when " *
                           "followed by subsequent indexing operations.")
            end
            isempty(selected) && cheb_error("MATLAB:TooManyOutputsDueToMissingBraces",
                                            "Brace indexing selected no components.")
            out = first(selected)
        else
            if iscell && !isempty(rest) && first(rest).type != "."
                cheb_error("MATLAB:subsDotMustFollow", "Only a dot field name can follow ()'s.")
            end
            out = selected
        end
    elseif ind.type == "." && (out isa Number || out isa AbstractArray{<:Number})
        cheb_error("MATLAB:structRefFromNonStruct",
                   "Dot indexing is not supported for variables of this type.")
    else
        out = _subsref_chain(out, (ind,))
    end
    return _ballfun_subsref_chain(out, rest)
end

function _ballfun_array_index(array, args, iscell)
    isempty(args) && return getindex(array)
    if length(args) == 1
        s = only(args)
        if s isa Integer
            value = array[s]
            return iscell ? fill(value, 1, 1) : value
        end
        s isa Colon && return colmat(array[:])
        size(s) == (0, 0) && return reshape(array[1:0], 0, 0)
        logical = s isa AbstractArray{Bool}
        selected = array[logical ? findall(vec(s)) : s]
        # Logical masks index a vector in its original orientation, even
        # when the mask is a matrix. Numeric indices keep their matrix shape.
        dims = size(array)
        indexdims = size(s)
        if count(!isone, dims) == 1 && (logical || count(!isone, indexdims) <= 1)
            d = findfirst(!isone, dims)
        elseif logical
            # A vector-shaped mask on a nonvector sets the orientation.
            # Masks with two or more nonsingleton axes select a column.
            d = count(!isone, indexdims) == 1 ? findfirst(!isone, indexdims) : 1
        else
            return selected
        end
        n = length(selected)
        return reshape(selected, ntuple(k -> k == d ? n : 1, n == 1 ? 2 : max(2, d)))
    end
    # MATLAB folds any trailing dimensions into the last supplied subscript.
    # Subscripts beyond the array's dimensions index implicit singleton axes.
    n = length(args)
    dims = ntuple(k -> k == n && n < ndims(array) ?
                      prod(size(array)[k:end]) : size(array, k), n)
    indexed = reshape(array, dims)
    if !iscell && all(s -> s isa Integer, args)
        for k in eachindex(args)
            args[k] <= dims[k] || cheb_error("MATLAB:badsubscript",
                "Index in position $k exceeds array bounds. Index must not exceed $(dims[k]).")
        end
        return indexed[args...]
    end
    indices = map(args) do s
        s isa Integer && return s:s
        s isa AbstractArray{Bool} && return findall(vec(s))
        return s isa AbstractArray ? vec(s) : s
    end
    selected = indexed[indices...]
    nd = max(2, something(findlast(!isone, size(selected)), 2))
    return reshape(selected, size(selected)[1:nd])
end

function _ballfun_array_subscript(s, k)
    s isa Colon && return s
    s isa AbstractArray{Bool} && return s
    s isa Bool && return s ? 1 : Int[]
    s isa AbstractArray && return map(i -> _ballfun_array_subscript(i, k), s)
    if s isa Real && isinteger(s) && 0 < s <= typemax(Int)
        return Int(s)
    end
    cheb_error("MATLAB:badsubscript",
               "Index in position $k is invalid. Array indices must be positive integers or logical values.")
end

# --------------------------------------------------------------------- get ---
"""
    get(f::BallFun, prop)

GET method for BALLFUN class (port of @ballfun/get.m): returns the property
specified in the string PROP: "coeffs", "isReal" or "domain".
"""
function get(f::BallFun, propName)
    p = String(propName)
    if p == "coeffs"
        return f.coeffs
    elseif p == "isReal"
        return f.isReal
    elseif p == "domain"
        return f.domain
    else
        cheb_error("CHEBFUN:BALLFUN:get:propName",
                   "$(p) is not a valid BALLFUN property.")
    end
end

# -------------------------------------------------------------------- size ---
"""
    size(f::BallFun)        -> (m, n, p)
    size(f::BallFun, k)

Size of a BALLFUN (port of @ballfun/size.m): the size of the tensor of
expansion coefficients of f, `(m, n, p)` for an m x n x p tensor of
coefficients (`()` for the empty BALLFUN).
"""
function Base.size(F::BallFun)
    if isempty(F)
        return ()
    end
    # Grab dimensions of underlying coefficient tensor:
    return size(F.coeffs)
end
Base.size(F::BallFun, k::Integer) = size(F)[k]

# ----------------------------------------------------------------- isempty ---
"""
    isempty(f::BallFun)

True for an empty BALLFUN (port of @ballfun/isempty.m).
"""
Base.isempty(f::BallFun) = isempty(f.coeffs)

# ------------------------------------------------------------------ vscale ---
"""
    vscale(f::BallFun)

Vertical scale of a BALLFUN (port of @ballfun/vscale.m): the maximum of the
absolute values of f on a coarse (65 x 65 x 65) tensor-product grid.
"""
function vscale(F::BallFun)
    if isempty(F)
        return Float64[]
    end
    # Convert to CFF values
    V = coeffs2vals(BallFun, coeffs3(F, 65, 65, 65))
    # Return the maximum of the absolute values of F
    return maximum(abs, V)
end

# ------------------------------------------------------------------ sample ---
"""
    X = sample(f)
    X = sample(f, m, n, p)

Values of a BALLFUN on a tensor-product grid (port of @ballfun/sample.m).

`sample(f)` returns the values of f on an m x n x p grid in (r, lambda,
theta), with (m, n, p) = size(f): Chebyshev points in r in [0, 1],
equispaced points in lambda in [-pi, pi) and equispaced points in theta in
[0, pi] (endpoints included).  `sample(f, m, n, p)` uses an m x n x p grid.
"""
function sample(f::BallFun, varargin...)
    if isempty(f)
        return zeros(0, 0, 0)
    end
    nargin = 1 + length(varargin)
    if nargin == 1
        m, n, p = size(f)
    elseif nargin == 2 || nargin == 3
        cheb_error("CHEBFUN:BALLFUN:sample:inputs", "Dimension not specified.")
    else
        m = Int(varargin[1])
        n = Int(varargin[2])
        p = Int(varargin[3])
        if (m <= 0) || (n <= 0) || (p <= 0)
            cheb_error("CHEBFUN:BALLFUN:sample:inputs",
                       "Number of sample points must be positive.")
        end
    end
    r = chebpts(2 * m - 1)
    r = r[m:end]
    l = pi .* trigpts(n)
    t = pi .* linspace(0, 1, p)
    return fevalm(f, r, l, t)
end

# ----------------------------------------------------------------- display ---
"""
    show(io, f::BallFun)

Display a BALLFUN (port of @ballfun/disp.m and display.m).
"""
function Base.show(io::IO, f::BallFun)
    if isempty(f)
        print(io, "    empty ballfun")
        return
    end
    S = size(f)
    vscl = vscale(f)
    println(io, "   ballfun object:")
    println(io, "      domain           r    lambda    theta    vertical scale")
    @printf(io, "     unit ball    %6i  %6i   %6i           %3.2g", S[1], S[2], S[3], vscl)
end
Base.show(io::IO, ::MIME"text/plain", f::BallFun) = show(io, f)

"""
    disp(f::BallFun)

Display a BALLFUN (port of @ballfun/disp.m).
"""
disp(f::BallFun) = (show(stdout, f); println(stdout))
