# Ports of @chebfun/norm.m, normest.m, innerProduct.m

"""
    norm(f::ChebFun, n="fro"; nargout=1)

Norm of a CHEBFUN.  For a scalar-valued `f`:

* `norm(f)` = `norm(f, 2)` = `norm(f, "fro")`: the L2 norm `sqrt(integral |f|^2)`
* `norm(f, 1)`: the L1 norm, `integral |f|`
* `norm(f, Inf)` / `norm(f, "inf")`: the L-infinity norm (maximum of `|f|`)
* `norm(f, -Inf)` / `norm(f, "-inf")`: the minimum of `|f|`
* `norm(f, p)` (numeric `p`): the Lp norm `(integral |f|^p)^(1/p)`

For array-valued `f` (or quasimatrices) these are the matrix norms: 1 (max
column 1-norm), 2 (largest singular value), "fro" (Frobenius), Inf (max of
the 1-norm of the rows), -Inf, p.

With `nargout = 2`, returns `(normF, normLoc)` where `normLoc` is the location
of the maximum (for the Inf/-Inf norms) or the column index (array-valued
1-norm).
"""
norm(f::AbstractChebfun; nargout::Int = 1) = _norm(f, "fro", nargout)
norm(f::AbstractChebfun, n; nargout::Int = 1) = _norm(f, n, nargout)
norm(f::AbstractChebfun, n::Real; nargout::Int = 1) = _norm(f, n, nargout)   # (ambiguity with LinearAlgebra)
function _norm(f, n, nargout)
    _ret(normF, normLoc) = nargout == 2 ? (normF, normLoc) : normF

    # Empty chebfun has norm 0:
    if _calc_isempty(f)
        return _ret(0.0, nothing)
    end

    normLoc = nothing
    if _calc_numel(f) > 1
        numCols = _calc_numel(f)
    else
        numCols = size(f.funs[1], 2)
    end

    ns = _calc_isstr(n) ? _calc_str(n) : n
    if numCols == 1
        # Norms of scalar-valued chebfuns:
        if ns == 1
            if nargout == 2
                cheb_error("CHEBFUN:CHEBFUN:norm:argout",
                           "Cannot return two outputs for 1-norms")
            end
            normF = sum(abs(f))
        elseif ns == 2 || ns == "fro"
            if nargout == 2
                cheb_error("CHEBFUN:CHEBFUN:norm:argout",
                           "Cannot return two outputs for 'fro'-norms")
            end
            f = copy(f)
            f.isTransposed = false
            normF = sqrt(abs(innerProduct(f, f)))
        elseif ns == Inf || ns == "inf"
            if isreal(f)
                normF, normLoc = minandmax(f)
                normF, idx = mfindmax(abs.(vec(normF)))
                normLoc = vec(normLoc)[idx]
            else
                normF, normLoc = findmax(conj(f) .* f)
                normF = sqrt(normF)
            end
        elseif ns == -Inf || ns == "-inf"
            normF, normLoc = findmin(conj(f) .* f)
            normF = msqrt(normF)
        elseif ns isa Number && isreal(ns)
            if nargout == 2
                cheb_error("CHEBFUN:CHEBFUN:norm:argout",
                           "Cannot return two outputs for p-norms.")
            end
            if mod(ns, 2) == 0
                normF = sum((conj(f) .* f) .^ (ns / 2))^(1 / ns)
            else
                normF = sum(abs(f) .^ ns)^(1 / ns)
            end
        else
            cheb_error("CHEBFUN:CHEBFUN:norm:unknownNorm",
                       "The only matrix norms available are 1, 2, inf, and 'fro'.")
        end
    else
        # Norms of array-valued chebfuns / quasimatrices:
        if _calc_first(f).isTransposed
            f = transpose(f)
        end
        if ns == 1
            fc = mat2cell(f)
            normF = zeros(1, length(fc))
            for k in eachindex(fc)
                normF[k] = norm(fc[k], 1)
            end
            normF, normLoc = mfindmax(vec(normF))
        elseif ns == 2
            if nargout == 2
                cheb_error("CHEBFUN:CHEBFUN:norm:argout",
                           "Cannot return two outputs for 2-norms of array-valued CHEBFUNs.")
            end
            s = svdvals(f)
            normF = s[1]
        elseif ns == "fro"
            if nargout == 2
                cheb_error("CHEBFUN:CHEBFUN:norm:argout",
                           "Cannot return two outputs for 'fro'-norms of array-valued CHEBFUNs.")
            end
            normF = sqrt(sum(sum(f .* conj(f))))
        elseif ns == Inf || ns == "inf"
            normF, normLoc = findmax(sum(abs(f), 2))
        elseif ns == -Inf || ns == "-inf"
            normF, normLoc = findmin(sum(abs(f), 2))
        elseif ns isa Number && isreal(ns)
            normF, normLoc = findmax(sum(abs(f) .^ ns, 2))
            normF = normF^(1 / ns)
        else
            cheb_error("CHEBFUN:CHEBFUN:norm:unknownNorm",
                       "The only matrix norms available are 1, 2, inf, and 'fro'.")
        end
    end

    # Discard possible imaginary rounding errors:
    normF = real(normF)
    return _ret(normF, normLoc)
end

"""
    normest(f::ChebFun)

Estimate of the 2-norm (the sum of the `normest` of the FUNs).
"""
function normest(f::AbstractChebfun)
    out = 0.0
    for fj in _calc_cols(f)
        out = 0.0
        for g in fj.funs
            out = out + normest(g)
        end
    end
    return out
end

"""
    innerProduct(f, g)

The L2 inner product `integral conj(f) g` of two CHEBFUNs (or a CHEBFUN and
a number).  For array-valued `f` (m columns) and `g` (n columns) the result is
the m x n matrix of the inner products of the columns; for scalar-valued
inputs it is a number.
"""
innerProduct(f::AbstractChebfun, g::AbstractChebfun) = _innerProduct_main(f, g)
innerProduct(f::AbstractChebfun, g::Union{Number,AbstractArray}) = _innerProduct_main(f, g)
innerProduct(f::Union{Number,AbstractArray}, g::AbstractChebfun) = _innerProduct_main(f, g)
function _innerProduct_main(f, g)
    # Convert a numerical input to a chebfun:
    if f isa Union{Number,AbstractArray}
        f = chebfun(f, domain(g))
    elseif g isa Union{Number,AbstractArray}
        g = chebfun(g, domain(f))
    end

    # Unbounded domains go through quasimatrices:
    # (cheb2quasi is the identity for a single-column CHEBFUN, so it is only
    # called for array-valued inputs.)
    if any(isinf, domain(f)) || any(isinf, domain(g))
        f = (f isa ChebFun && numColumns(f) == 1) ? f : cheb2quasi(f)
        g = (g isa ChebFun && numColumns(g) == 1) ? g : cheb2quasi(g)
    end

    numColsF = numColumns(f)
    numColsG = numColumns(g)

    # Initialise:
    out = zeros(numColsF, numColsG)

    if _calc_numel(f) == 1 && _calc_numel(g) == 1
        # Array-valued CHEBFUN case:

        # Convert to the same tech if one is periodic and the other is not:
        if !isPeriodicTech(f.funs[1]) && isPeriodicTech(g.funs[1])
            g = chebfun(g, g.domain, "tech", get(f.funs[1], :tech))
        elseif isPeriodicTech(f.funs[1]) && !isPeriodicTech(g.funs[1])
            f = chebfun(f, f.domain, "tech", get(g.funs[1], :tech))
        end

        # Overlap the CHEBFUN objects:
        if !(length(f.domain) == length(g.domain) && f.domain == g.domain)
            f, g = overlap(f, g)
        end

        # Compute the inner product (using FUN/INNERPRODUCT):
        for k in eachindex(f.funs)
            ip = innerProduct(f.funs[k], g.funs[k])
            out = out .+ ip
        end
    else
        # Quasimatrix case:
        fc = mat2cell(f)
        gc = mat2cell(g)
        out = zeros(numColsF, numColsG)
        for j in 1:numColsF
            for k in 1:numColsG
                ip = innerProduct(fc[j], gc[k])
                if ip isa Complex && eltype(out) <: Real
                    out = Matrix{ComplexF64}(out)
                end
                out[j, k] = ip
            end
        end
    end
    return size(out) == (1, 1) ? out[1] : out
end
