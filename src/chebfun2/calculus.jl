# Ports of the calculus methods of @separableApprox: sum, sum2, integral2,
# integral, quad2d, dblquad, cumsum, cumsum2, diff, gradient, grad,
# laplacian, lap, biharmonic, biharm, mean, mean2, std, std2, median, prod,
# cumprod, diag, trace, surfacearea.

# ------------------------------------------------------------ integration ----
"""
    sum(f::SeparableApprox, dim = 1)

Definite integration of a SEPARABLEAPPROX in one variable (port of
@separableApprox/sum.m): `sum(f, 1)` integrates over y and returns a row
CHEBFUN in x; `sum(f, 2)` integrates over x and returns a column CHEBFUN in
y.
"""
function Base.sum(f::SeparableApprox, dim::Integer = 1)
    # Empty check:
    isempty(f) && return Float64[]
    # Get the low rank representation for f.
    cols, D, rows = cdr(f; nargout = 3)
    dom = f.domain
    if dim == 1
        # Integrate over y:
        out = mtimes(rows, transpose(_sa_rowmat(sum(cols)) * D))
        if out isa ChebFun
            return simplify(transpose(out), nothing, "globaltol")
        else
            # f = double
            return transpose(chebfun(out, dom[1:2]))
        end
    elseif dim == 2
        out = mtimes(cols, D * transpose(_sa_rowmat(sum(rows))))
        if out isa ChebFun
            return simplify(out, nothing, "globaltol")
        else
            # f = double
            return chebfun(out, dom[3:4])
        end
    else
        cheb_error("SEPARABLEAPPROX:sum:unknown", "Undefined function 'sum' for that dimension")
    end
end

# A 1 x k row matrix from the output of sum(chebfun) (number or row).
_sa_rowmat(x::Number) = fill(x, 1, 1)
_sa_rowmat(x::AbstractArray) = reshape(x, 1, :)

"""
    I = integral2(f)
    I = integral2(f, [a, b, c, d])
    I = integral2(f, c)

Double integral of a SEPARABLEAPPROX over its domain, over a subrectangle,
or over the region enclosed by the complex-valued CHEBFUN `c` (Green's
theorem) (port of @separableApprox/integral2.m).
"""
function integral2(f::SeparableApprox, c = nothing)
    # Empty check:
    isempty(f) && return 0.0
    # Get the low rank representation for f.
    cols, D, rows = cdr(f; nargout = 3)
    if c === nothing
        # Double definite integral:
        I = _sa_rowmat(sum(cols)) * D * transpose(_sa_rowmat(sum(rows)))
        return I[1]
    else
        if c isa ChebFun
            # Integral in area enclosed by CHEBFUN.
            if !isreal(c)
                # Use Green's theorem to do integration over the domain contained
                # by the CHEBFUN.
                dom = f.domain
                op = (x, y) -> sum(chebfun(s -> feval(f, s * x, s * y) * s, [0, 1]))
                Fs = chebfun2(op, dom, "vectorize")
                x = chebfun2((x, y) -> x, dom)
                y = chebfun2((x, y) -> y, dom)
                F = vertcat(uminus(times(Fs, y)), times(Fs, x))
                return integral(F, c)
            else
                cheb_error("CHEBFUN:SEPARABLEAPPROX:integral2:input",
                           "Integration path must be complex-valued")
            end
        elseif _sa_isnumericarg(c)
            # Integral over restricted rectangle
            restriction = c
            if length(restriction) == 4
                # Calculate integral over restriction rectangle.
                g = restrict(f, restriction)
                if g isa SeparableApprox
                    return integral2(restrict(f, restriction))
                elseif g isa ChebFun
                    return sum(restrict(f, restriction))
                else
                    return g
                end
            else
                cheb_error("CHEBFUN:SEPARABLEAPPROX:integral2:baddomain",
                           "Domain should have four corners.")
            end
        else
            cheb_error("CHEBFUN:SEPARABLEAPPROX:integral2:nargin", "Too many input arguments.")
        end
    end
end

"""
    I = sum2(f)

Double integral of a SEPARABLEAPPROX over its domain (port of
@separableApprox/sum2.m).
"""
sum2(f::SeparableApprox, varargin...) = integral2(f, varargin...)

"""
    I = integral(f)
    I = integral(f, g)

Complete definite integral of a SEPARABLEAPPROX, or its line integral along
the curve defined by the real- or complex-valued CHEBFUN g (port of
@separableApprox/integral.m).
"""
function integral(f::SeparableApprox, varargin...)
    if length(varargin) == 0                   # Another way to do sum2(f)
        return integral2(f)
    else
        if !(varargin[1] isa ChebFun)          # Line integral over a CHEBFUN
            return integral2(f, varargin...)
        else
            # Get curve:
            c = varargin[1]
            # Line integral:
            return sum(times(compose(c, f), abs(diff(c))))
        end
    end
end

"""
    I = quad2d(f, a, b, c, d)

Definite integral of a SEPARABLEAPPROX over [a, b] x [c, d] (port of
@separableApprox/quad2d.m).
"""
function quad2d(f::SeparableApprox, a, b, c, d, varargin...)
    # Is [a b c d]  subset of the domain of f ?
    dom = f.domain
    if (a < dom[1]) || (b > dom[2]) || (c < dom[3]) || (d > dom[4])
        cheb_error("CHEBFUN:SEPARABLEAPPROX:quad2d:domain",
                   "Can only integrate within the SEPARABLEAPPROX's domain")
    end
    # Form a new SEPARABLEAPPROX and integrate. (This can be faster.)
    return integral2(restrict(f, [a, b, c, d])) # Any extra arguments are ignored.
end

"""
    I = dblquad(f, a, b, c, d)

Definite integral of a SEPARABLEAPPROX over [a, b] x [c, d]; a wrapper for
quad2d (port of @separableApprox/dblquad.m).
"""
dblquad(f::SeparableApprox, a, b, c, d, varargin...) = quad2d(f, a, b, c, d)

"""
    cumsum(f::SeparableApprox, dim = 1)

Indefinite integral of a SEPARABLEAPPROX with respect to y (dim = 1) or x
(dim = 2) (port of @separableApprox/cumsum.m).
"""
function Base.cumsum(f::SeparableApprox, dim::Integer = 1)
    # Check for empty:
    isempty(f) && return Float64[]
    f = copy(f)
    if dim == 1
        # CUMSUM along the y-variable.
        f.cols = cumsum(f.cols)
    elseif dim == 2
        # CUMSUM along the rows.
        f.rows = cumsum(f.rows)
    else
        cheb_error("CHEBFUN:SEPARABLEAPPROX:cumsum:dim", "Integration direction must be x or y.")
    end
    return f
end

"""
    cumsum2(f::SeparableApprox)

Double indefinite integral `int_c^y int_a^x f(s,t) ds dt` (port of
@separableApprox/cumsum2.m).
"""
function cumsum2(f::SeparableApprox)
    # Check for empty:
    isempty(f) && return Float64[]
    f = copy(f)
    f.cols = cumsum(f.cols)   # CUMSUM along the columns.
    f.rows = cumsum(f.rows)   # CUMSUM along the rows.
    return f
end

"""
    cumprod(f::SeparableApprox, dim)

Indefinite product integral: `exp(cumsum(log(f), dim))` (port of
@separableApprox/cumprod.m).
"""
Base.cumprod(f::SeparableApprox) = exp(cumsum(log(f)))
Base.cumprod(f::SeparableApprox, dim::Integer) = exp(cumsum(log(f), dim))

"""
    prod(f::SeparableApprox, dim = 1)

Product integral: the chebfun `exp(sum(log(f), dim))` (port of
@separableApprox/prod.m).
"""
function Base.prod(f::SeparableApprox, dim::Integer = 1)
    if length(dim) != 1
        cheb_error("CHEBFUN:SEPARABLEAPPROX:prod:dim", "DIM should be either 1 or 2.")
    end
    return exp(sum(log(f), dim))
end

# ---------------------------------------------------------- differentiation --
"""
    diff(F::SeparableApprox, k = 1, dim = 1)
    diff(F, [nx, ny])

Derivative of a SEPARABLEAPPROX (port of @separableApprox/diff.m): the k-th
derivative in y (dim = 1, default) or x (dim = 2); `diff(F, [nx, ny])` is the
partial derivative of order nx in x and ny in y.
"""
function Base.diff(F::SeparableApprox, k = 1, dim = nothing)
    # Empty check:
    isempty(F) && return F
    nargin3 = dim !== nothing
    # Default to partial derivative in y:
    if !nargin3
        dim = 1
    elseif length(dim) != 1
        cheb_error("CHEBFUN:SEPARABLEAPPROX:diff:dim1", "Dim should be either 1 or 2.")
    end
    F = copy(F)
    # Diff the individual column and row slices:
    if length(k) == 2 && !nargin3
        F.cols = diff(F.cols, Int(k[2]))
        F.rows = diff(F.rows, Int(k[1]))
    elseif dim == 1
        F.cols = diff(F.cols, Int(k isa Number ? k : k[1]))
    elseif dim == 2
        F.rows = diff(F.rows, Int(k isa Number ? k : k[1]))
    else
        cheb_error("CHEBFUN:SEPARABLEAPPROX:diff:dim2", "Can compute derivative in x or y only.")
    end
    return F
end

"""
    G = gradient(f)                       # a CHEBFUN2V (f_x ; f_y)
    fx, fy = gradient(f; nargout = 2)

Numerical gradient of a SEPARABLEAPPROX (port of
@separableApprox/gradient.m).
"""
function gradient(f::SeparableApprox; nargout::Int = 1)
    fx = diff(f, 1, 2)   # diff in x-variable
    fy = diff(f, 1, 1)   # diff in y-variable
    F = chebfun2v(fx, fy)
    if nargout <= 1
        return F
    else
        return Tuple(F.components)
    end
end

"""
    grad(f; nargout = 1)

Shorthand for GRADIENT (port of @separableApprox/grad.m).
"""
grad(f::SeparableApprox; nargout::Int = 1) = gradient(f; nargout = nargout)

"""
    laplacian(f)

Laplacian f_xx + f_yy of a SEPARABLEAPPROX (port of
@separableApprox/laplacian.m).
"""
laplacian(f::SeparableApprox) = plus(diff(f, 2, 2), diff(f, 2, 1))

"""lap(f): shorthand for LAPLACIAN (port of @separableApprox/lap.m)."""
lap(f::SeparableApprox) = laplacian(f)

"""
    biharmonic(f)

Biharmonic operator f_xxxx + f_yyyy + 2 f_xxyy of a SEPARABLEAPPROX (port
of @separableApprox/biharmonic.m).
"""
biharmonic(f::SeparableApprox) =
    plus(plus(diff(f, 4, 2), diff(f, 4, 1)), mtimes(2, diff(diff(f, 2, 1), 2, 2)))

"""biharm(f): shorthand for BIHARMONIC (port of @separableApprox/biharm.m)."""
biharm(f::SeparableApprox) = biharmonic(f)

# -------------------------------------------------------------- statistics ---
"""
    mean(f::SeparableApprox, dim = 1)

Mean of a SEPARABLEAPPROX in the y-direction (dim = 1) or x-direction
(dim = 2), a CHEBFUN (port of @separableApprox/mean.m).
"""
function mean(f::SeparableApprox, dim::Integer = 1)
    # Empty check:
    isempty(f) && return ChebFun()
    dom = f.domain
    s = sum(f, dim)
    if dim == 1
        return mrdivide(s, dom[4] - dom[3]) # Mean in the y direction (default)
    elseif dim == 2
        return mrdivide(s, dom[2] - dom[1]) # Mean in the x direction
    else
        cheb_error("CHEBFUN:SEPARABLEAPPROX:mean:dim", "Mean not in x or y direction.")
    end
end

"""
    mean2(f)

Mean of a SEPARABLEAPPROX: integral2(f)/area (port of
@separableApprox/mean2.m).
"""
function mean2(f::SeparableApprox)
    isempty(f) && return nothing
    # Apply the formula:
    return sum2(f) / domainarea(f)
end

"""
    std2(f)

Standard deviation of a SEPARABLEAPPROX: sqrt(mean2(|f - mean2(f)|^2))
(port of @separableApprox/std2.m).
"""
function std2(f::SeparableApprox)
    h = minus(f, mean2(f))
    return msqrt(mean2(times(h, conj(h))))
end

"""
    std(f::SeparableApprox, flag = nothing, dim = 1)

Standard deviation of a SEPARABLEAPPROX along y (dim = 1) or x (dim = 2), a
CHEBFUN (port of @separableApprox/std.m).  FLAG is ignored.
"""
function std(f::SeparableApprox, flag = nothing, dim = 1)
    # Empty check:
    isempty(f) && return ChebFun()
    dom = f.domain
    if dim == 1          # y-variable.
        mf = transpose(mean(f, 1))
        mx = chebfun2(VecOp((x, y) -> _sa_fevalshape(mf, x)), dom)
        return transpose(sqrt(mtimes(1 / (dom[4] - dom[3]), sum(power(minus(f, mx), 2), 1))))
    elseif dim == 2      #  x-variable.
        mf = mean(f, 2)
        my = chebfun2(VecOp((x, y) -> _sa_fevalshape(mf, y)), dom)
        return sqrt(mtimes(1 / (dom[2] - dom[1]), sum(power(minus(f, my), 2), 2)))
    else
        cheb_error("CHEBFUN:SEPARABLEAPPROX:std:dim", "Third argument should have value 1 or 2.")
    end
end

# feval of a CHEBFUN at an array, keeping the shape of the array.
_sa_fevalshape(f::ChebFun, x::AbstractArray) = reshape(feval(f, vec(x)), size(x))
_sa_fevalshape(f::ChebFun, x::Number) = feval(f, x)

"""
    g = median(f::SeparableApprox, dim = 1)

CHEBFUN of the median of f along y (dim = 1) or x (dim = 2), computed from a
2049 x 2049 tensor sample (port of @separableApprox/median.m).
"""
function median(f::SeparableApprox, dim::Integer = 1)
    # Empty check:
    isempty(f) && return f
    dom = f.domain
    # We do not know how to achieve this in an efficient way so we are just
    # going to the do the tensor product median.
    grid = 2049
    vals = sample(f, grid, grid)   # sample on tensor grid.
    mX = vec(median(vals, dims = dim))     # discrete median.
    interval = dim == 1 ? dom[1:2] : dom[3:4]
    g = chebfun(mX, interval)              # Form CHEBFUN.
    return simplify(g, nothing, "globaltol")    # Simplify.
end

# --------------------------------------------------------------- diagonal ----
"""
    g = diag(f, c = 0)

The CHEBFUN g(x) = f(x, x + c) (port of @separableApprox/diag.m).
"""
function diag(f::SeparableApprox, c::Number = 0)
    # Check for empty:
    isempty(f) && return ChebFun()
    if !(c isa Number)
        cheb_error("CHEBFUN:SEPARABLEAPPROX:diag:diag", "Second argument to diag should be a double.")
    end
    dom = f.domain
    dom = [max(dom[1], dom[3] - c), min(dom[2], dom[4] - c)] # Find domain of diagonal.
    return chebfun(VecOp(x -> _sa_tocol(feval(f, x, x .+ c))), dom)   # Construct the diagonal.
end
_sa_tocol(v::Number) = v
_sa_tocol(v::AbstractArray) = vec(v)

"""
    t = trace(f)

Integral of f along its diagonal, sum(diag(f)) (port of
@separableApprox/trace.m).
"""
trace(f::SeparableApprox) = sum(diag(f))
LinearAlgebra.tr(f::SeparableApprox) = trace(f)

"""
    I = surfacearea(f)
    I = surfacearea(f, [a, b, c, d])
    I = surfacearea(f, c)

Surface area of a SEPARABLEAPPROX over its domain, over a subrectangle, or
along a CHEBFUN curve (port of @separableApprox/surfacearea.m).
"""
function surfacearea(f::SeparableApprox, varargin...)
    if length(varargin) > 0
        if _sa_isnumericarg(varargin[1])
            if length(varargin[1]) == 4
                # Restricted surface area over rectangular region.
                dom = varargin[1]
                f = restrict(f, dom)
            else
                cheb_error("CHEBFUN:SEPARABLEAPPROX:surfacearea:domain", "Bad domain.")
            end
        elseif varargin[1] isa ChebFun
            f = restrict(f, varargin[1])
            # Surface area is now just the arc length.
            return sum(sqrt(plus(1, power(diff(f), 2))))
        else
            cheb_error("CHEBFUN:SEPARABLEAPPROX:surfacearea:domain", "Bad restricting domain.")
        end
    end
    # First order derivatives:
    fx = diff(f, 1, 2)
    fy = diff(f, 1, 1)
    # Integrand:
    G = plus(plus(1, power(fx, 2)), power(fy, 2))
    S = sqrt(G)
    # Surface area:
    return integral2(S)
end
