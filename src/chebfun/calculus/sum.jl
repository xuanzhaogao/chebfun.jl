# Port of @chebfun/sum.m

"""
    sum(F::ChebFun)
    sum(F, [a, b])  /  sum(F, a, b)
    sum(F, dim)

Definite integral of a CHEBFUN.

`sum(F)` is the integral of a column CHEBFUN `F` over its domain of
definition.  `sum(F, [a, b])` and `sum(F, a, b)` integrate over `[a, b]`,
which must be a subdomain of `F.domain`.  `a` and `b` may also be CHEBFUN
objects, in which case the result is the CHEBFUN `G(x) = sum(F, a(x), b(x))`.

`sum(F, 2)` sums over the second dimension of `F`, i.e. adds up its columns.
For a row CHEBFUN (`F.isTransposed`) the roles of the dimensions are swapped.

For array-valued `F` (or a quasimatrix) the integrals of the columns are
returned as a 1 x m `Matrix` (an m-`Vector` if `F` is transposed).
"""
function sum(F::AbstractChebfun, a, b)
    return _sum(F, a, b, true)
end
sum(F::AbstractChebfun, a::AbstractArray) = _sum_2args(F, a)   # (resolves an ambiguity with Base)
sum(F::AbstractChebfun, a) = _sum_2args(F, a)
function _sum_2args(F, a)
    if numel(a) == 2
        return _sum(F, a[1], a[2], true)
    elseif numel(a) == 1
        return _sum(F, a isa AbstractArray ? a[1] : a, nothing, false)
    end
    return _sum(F, nothing, nothing, false)
end
sum(F::AbstractChebfun) = _sum(F, nothing, nothing, false)

function _sum(F::AbstractChebfun, a, b, doSubDomain::Bool)
    F1 = _calc_first(F)
    dim = F1.isTransposed ? 2 : 1
    if !doSubDomain && a !== nothing
        dim = a
    end

    if _calc_isempty(F)
        if xor(F1.isTransposed, dim == 2)
            return F
        else
            return 0
        end
    end

    cols = _calc_cols(F)
    if xor(F1.isTransposed, dim == 2)           # Sum over the columns:
        return _sum_sumColumns(F)
    elseif doSubDomain                          # Integrate over a subdomain:
        out = [_sum_sumSubDom(f, a, b) for f in cols]
        if out[1] isa AbstractChebfun
            out = length(out) == 1 ? out[1] : hcat(out...)
            return F1.isTransposed ? transpose(out) : out
        end
    else                                        # Integrate over the whole domain:
        out = [_sum_sumFullDom(f) for f in cols]
    end
    out = reduce(hcat, [rowmat(o) for o in out])     # [out{:}]
    if F1.isTransposed
        out = vec(transpose(out))
        return length(out) == 1 ? out[1] : out
    end
    return length(out) == 1 ? out[1] : out
end

function _sum_sumColumns(f::ChebFun)
    f = copy(f)
    f.funs = [sum(g, 2) for g in f.funs]
    f.pointValues = sum(f.pointValues; dims = 2)
    return f
end
function _sum_sumColumns(F::Quasimatrix)
    s = F.columns[1]
    for k in 2:length(F.columns)
        s = s + F.columns[k]
    end
    return s
end

function _sum_sumFullDom(f::ChebFun)
    out = 0
    for g in f.funs
        out = out .+ sum(g)
    end
    if mtrue(isnan.(out))
        out = NaN
    end
    return out
end

function _sum_sumSubDom(f::ChebFun, a, b)
    d1 = f.domain[1]
    d2 = f.domain[end]

    if !isreal(a) || !isreal(b)
        cheb_error("CHEBFUN:CHEBFUN:sum:sumSubDom:complex",
                   "Chebfun/sum does not support complex limits of integration.")
    end

    if a isa Number && b isa Number
        if min(a, b) < d1 || max(a, b) > d2
            cheb_error("CHEBFUN:CHEBFUN:sum:sumSubDom:ab", "Not a valid subdomain.")
        elseif a == d1 && b == d2
            return sum(f)
        end
        out = cumsum(f)
        return feval(out, b) .- feval(out, a)
    end

    numCols = numColumns(f)
    if numCols > 1
        out = Vector{ChebFun}(undef, numCols)
        for k in numCols:-1:1
            fk = extractColumns(f, k)
            out[k] = _sum_sumSubDom(fk, a, b)
        end
        return Quasimatrix(out)
    end

    if a isa ChebFun && b isa ChebFun
        out = cumsum(f)
        out = compose(b, out) - compose(a, out)
    elseif b isa ChebFun
        if a < d1
            cheb_error("CHEBFUN:CHEBFUN:sum:sumSubDom:a", "Not a valid subdomain.")
        end
        out = cumsum(f)
        out = compose(b, out) - feval(out, a)
    elseif a isa ChebFun
        if b > d2
            cheb_error("CHEBFUN:CHEBFUN:sum:sumSubDom:b", "Not a valid subdomain.")
        end
        out = cumsum(f)
        out = feval(out, b) - compose(a, out)
    end
    return out
end
