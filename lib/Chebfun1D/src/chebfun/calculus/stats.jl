# Ports of @chebfun/mean.m, std.m, var.m, cov.m, prod.m, cumprod.m,
# integral.m, quad.m

"""
    mean(f::ChebFun)
    mean(f, dim)
    mean(f, g)

`mean(f)` is the mean value of the CHEBFUN `f` over its domain (for an
unbounded domain: the limit at infinity, if it exists).  `mean(f, 2)` is the
average of the columns of an array-valued `f`, `mean(f, 1) = mean(f)`;
`mean(f, g)` is the average `0.5*(f + g)` of two CHEBFUNs.  For a row CHEBFUN
the roles of the dimensions are swapped.
"""
mean(f::AbstractChebfun) = _mean(f, nothing)
mean(f::AbstractChebfun, g) = _mean(f, g)
mean(f::AbstractChebfun, g::AbstractArray) = _mean(f, g)   # (resolves an ambiguity with Statistics)

function _mean(f, g)
    F1 = _calc_first(f)
    if F1.isTransposed
        if g === nothing
            g = 2
        end
        if g isa Number && (g == 1 || g == 2)
            return transpose(mean(transpose(f), 3 - g))
        else
            return transpose(mean(transpose(f), transpose(g)))
        end
    else    # f is not transposed
        if g === nothing
            dom = domain(f)
            infEnds = isinf.(dom[[1, end]])
            if !any(infEnds)
                # On a bounded domain, the mean is the integral over the length.
                h = sum(f) ./ (dom[end] - dom[1])
            elseif infEnds == [true, false]
                # On [-inf b], the mean is the value at -inf:
                h = f.pointValues[1]
            elseif infEnds == [false, true]
                # On [a inf], the mean is the value at inf:
                h = f.pointValues[end]
            else
                # On [-inf inf] it is the value at +-inf if they agree:
                if abs(f.pointValues[1] - f.pointValues[end]) < maximum(_calc_vscale(f) * eps())
                    h = f.pointValues[1]
                else
                    h = NaN
                end
            end
            return h
        else  # case of 2 inputs
            if g isa Number && g == 2
                # Average the columns:
                return sum(f, 2) / size(f, 2)
            elseif g isa Number && g == 1
                return mean(f)
            else
                return 0.5 * (f + g)
            end
        end
    end
end

"""
    std(f::ChebFun)

Standard deviation of a CHEBFUN over its domain, `sqrt(var(f))`.
"""
std(f::AbstractChebfun) = sqrt.(var(f))    # (elementwise for array-valued f)

"""
    var(f::ChebFun)

Variance of a CHEBFUN over its domain, `mean(|f - mean(f)|^2)`.  For an
array-valued `f` the variances of the columns (a 1 x m row).
"""
function var(f::AbstractChebfun)
    if !_calc_first(f).isTransposed
        Y = f - mean(f)
        return mean(Y .* conj(Y))
    else
        return transpose(var(transpose(f)))
    end
end

"""
    cov(f::ChebFun)
    cov(f, g)

Covariance.  `cov(f)` is the variance of a scalar-valued CHEBFUN, and the
covariance matrix of the columns of an array-valued CHEBFUN (or
quasimatrix).  `cov(f, g)` is the matrix of covariances of the columns of
`f` and `g` (which must have the same size).
"""
function cov(f::AbstractChebfun, args...)
    g = length(args) >= 1 ? args[1] : nothing
    nargin = 1 + length(args)
    # Trivial case:
    if _calc_isempty(f)
        return NaN
    end
    if nargin == 2 && !all(size(f) .== size(g))
        cheb_error("CHEBFUN:CHEBFUN:cov:size", " CHEBFUN dimensions do not agree.")
    end
    if nargin == 3
        cheb_error("CHEBFUN:CHEBFUN:cov:nargin",
                   "CHEBFUN/COV does not support normalization.")
    end

    if _calc_first(f).isTransposed
        if nargin == 1
            return transpose(cov(transpose(f)))
        else
            return transpose(cov(transpose(f), transpose(g)))
        end
    end

    if nargin == 1 # COV(f)
        if numColumns(f) == 1
            return var(f)
        else
            Y = f - mean(f)
            m = mean(Y .* conj(Y))
            out = Matrix{eltype(m)}(diagm(vec(m)))
            Y = mat2cell(Y)
            for j in eachindex(Y)
                for k in j+1:length(Y)
                    v = mean(Y[j] .* conj(Y[k]))
                    if v isa Complex && eltype(out) <: Real
                        out = Matrix{ComplexF64}(out)
                    end
                    out[j, k] = v
                    out[k, j] = conj(out[j, k])
                end
            end
            return out
        end
    else           # COV(f, g)
        Y = cheb2cell(f - mean(f))
        Z = cheb2cell(g - mean(g))
        n = numColumns(f)
        out = zeros(n, n)
        for j in eachindex(Y)
            for k in eachindex(Y)
                v = mean(Y[j] .* conj(Z[k]))
                if v isa Complex && eltype(out) <: Real
                    out = Matrix{ComplexF64}(out)
                end
                out[j, k] = v
            end
        end
        return out
    end
end

"""
    prod(F::ChebFun)
    prod(F, dim)

`prod(F)` is the product integral `exp(sum(log(F)))` of `F` along its
continuous dimension; `prod(F, 2)` (for a column CHEBFUN) is the pointwise
product of the columns of an array-valued `F` (or quasimatrix).
"""
function prod(F::AbstractChebfun, dim = nothing)
    continuousDim = _calc_first(F).isTransposed ? 2 : 1
    if dim === nothing
        dim = continuousDim
    end
    if dim == continuousDim
        return exp.(sum(log(F), dim))     # (MATLAB exp is elementwise)
    else
        return _prod_prodDiscrete(F)
    end
end

function _prod_prodDiscrete(f)
    f = cheb2quasi(f)
    cols = _calc_cols(f)
    p = cols[1]
    for k in 2:length(cols)
        p = p .* cols[k]
    end
    return p
end

"""
    cumprod(F::ChebFun)

Indefinite product integral `exp(cumsum(log(F)))` of each column of `F`.
"""
function cumprod(F::AbstractChebfun)
    cols = [exp(cumsum(log(f))) for f in _calc_cols(F)]
    return F isa Quasimatrix ? Quasimatrix(cols) : cols[1]
end

"""
    integral(f::ChebFun)
    integral(f, a, b)

Definite integral of a CHEBFUN: `integral(f) = sum(f)`, `integral(f, a, b) =
sum(f, a, b)` (`a`, `b` may be CHEBFUNs).
"""
function integral(f::AbstractChebfun, a = nothing, b = nothing, varargin...)
    if length(varargin) > 0
        cheb_warn("CHEBFUN:CHEBFUN:integral:nargin", "Too many input arguments.")
    end
    if a === nothing
        return sum(f)
    else
        return sum(f, a, b)
    end
end

"""
    quad(f::ChebFun)

Deprecated; throws an error.  Use `integral(f)`.
"""
quad(f::AbstractChebfun, varargin...) =
    cheb_error("CHEBFUN:CHEBFUN:quad:deprecated",
               "QUAD(F) for CHEBFUN input F is no longer supported. Use INTEGRAL(F).")
