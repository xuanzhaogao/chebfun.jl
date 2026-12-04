# Ports of @chebfun/poly.m, polyval.m, polyfit.m, polyfitL1.m, range.m,
# residue.m, find.m, kron.m, diag.m, fzero.m, normal.m

"""
    poly(f::ChebFun)
    poly(f, n)

Polynomial coefficients (in descending powers, MATLAB convention) of the
`n`-th FUN of `f` (default: the first one; a warning is issued if `f` has
several FUNs).  The coefficients refer to the variable on the domain of
that FUN.
"""
function poly(f::AbstractChebfun, n = nothing)
    if _calc_numel(f) > 1
        try
            f = quasi2cheb(f)
        catch
            cheb_error("CHEBFUN:CHEBFUN:poly:quasi", "POLY does not support quasimatrices.")
        end
    end
    nfuns = length(f.funs)
    if n === nothing
        if nfuns > 1
            cheb_warn("CHEBFUN:CHEBFUN:poly:multipleFuns",
                      "F has more than one FUN.  Only the polynomial coefficients of the first FUN are returned.")
        end
        n = 1
    end
    if n > nfuns
        cheb_error("CHEBFUN:CHEBFUN:poly:nfuns", "Chebfun only has $(nfuns) FUNS")
    elseif !(n isa Number) || n < 0 || mround(n) != n
        cheb_error("CHEBFUN:CHEBFUN:poly:input2", "N should be a positive scalar integer.")
    end
    return poly(f.funs[Int(n)])
end

"""
    y = polyval(p, x::ChebFun)

Evaluate the polynomial with coefficients `p` (descending powers) at the
CHEBFUN `x` (Horner's scheme).  If `p` is a matrix, each column is a
polynomial and the result is array-valued (then `x` must be scalar-valued).
"""
polyval(p::AbstractVector, x::AbstractChebfun) = _polyval(p, x)
polyval(p::AbstractMatrix, x::AbstractChebfun) = _polyval(p, x)
function _polyval(p, x)
    P = p isa AbstractVector ? reshape(p, :, 1) : p
    if size(P, 2) > 1 && numColumns(x) > 1
        cheb_error("CHEBFUN:CHEBFUN:polyval:dimMismatch",
                   "Input P must be a column vector or X must be a scalar-valued CHEBFUN.")
    end
    isTrans = _calc_first(x).isTransposed
    if isTrans
        x = transpose(x)
    end
    x = repmat(x, 1, size(P, 2))
    prow = j -> (size(P, 2) == 1 ? P[j, 1] : P[j:j, :])
    y = 0 * x + prow(1)
    for j in 2:size(P, 1)
        y = y .* x + prow(j)
    end
    if isTrans
        y = transpose(y)
    end
    return y
end

"""
    f = polyfit(y::ChebFun, n)

Least-squares (L2) polynomial approximation of degree `n` to the CHEBFUN `y`
on its domain (computed via Legendre coefficients).  For a smooth periodic
(trig) `y`, the truncated trigonometric series of degree `n`.
"""
function polyfit(y::ChebFun, n)
    if !(n isa Number) || mround(n) != n
        cheb_error("CHEBFUN:CHEBFUN:polyfit:input2", "N must be scalar integer.")
    end
    n = Int(n)
    if any(isinf, y.domain)
        cheb_error("CHEBFUN:CHEBFUN:polyfit:unbounded", "Unbounded domains are not supported.")
    end
    if n > length(y) && length(y.funs) == 1 && y.funs[1] isa ClassicFun &&
       y.funs[1].onefun isa ChebTech
        # Nothing to do here!
        return y
    end

    # (isPeriodicTech(y) of @chebfun, inlined.)
    if isPeriodicTech(y.funs[1])
        # Compute the best trigonometric polynomial approximation:
        c = truncCoeffs(y.funs[1], n)
        return chebfun(c, y.domain, "coeffs", "periodic")
    end

    # Compute first n+1 Legendre coeffs:
    cleg = _calc_colmat(legcoeffs(y, n + 1))
    c = zeros(eltype(cleg), size(cleg))
    # Convert to Chebyshev coeffs:
    for k in 1:size(c, 2)
        c[:, k] = vec(leg2cheb(cleg[:, k]))
    end
    f = chebfun(c, [y.domain[1], y.domain[end]], "coeffs")
    if y.isTransposed
        f = transpose(f)
    end
    return f
end

"""
    p = polyfitL1(f::ChebFun, n)

Best L1 polynomial approximation of degree `n` to the CHEBFUN `f` (Watson's
algorithm: Newton iteration on the sign-change locations of `f - p`).
"""
function polyfitL1(f::ChebFun, n)
    n = Int(n)
    if length(f) <= n + 1 && length(domain(f)) == 2
        return f
    end

    tol = 1e-10
    a, b = f.domain[1], f.domain[end]

    # Initial guess: interpolant at Chebyshev points of the 2nd kind:
    x = chebpts(n + 3, [a, b])
    x = x[2:end-1]
    p_interp = chebfun_interp1(x, feval(f, x), [a, b])
    r = roots(f - p_interp)

    if numel(r) == numel(x)
        # Canonical points are the optimal solution.
        p = p_interp
    else
        r = roots(f - p_interp)
        sums = sign(feval(f - p_interp, a)) .* _polyfitL1_intpsign(n, r, [a, b])
        sumshistory = norm(sums, Inf)
        itwatson = 100
        ii = 0
        for outer ii in 1:itwatson   # Watson update
            r = roots(f - p_interp)
            g = sign(feval(f - p_interp, a)) .* _polyfitL1_intpsign(n, r, [a, b])
            A = _polyfitL1_clenshaw_vec_chebU(2 .* (r .- a) ./ (b - a) .- 1, eye(n + 1))
            dfp = diff(f - p_interp)
            D = diagm(2 ./ abs.(feval(dfp, r)))
            H = A' * D * A
            dc = H \ vec(g)
            dp = chebfun(ultra2ultra(dc, 1, 0), [a, b], "coeffs")
            # Backtracking line search:
            gam = 1.0
            pnow = p_interp
            while gam > 1e-5
                p_interp = pnow + gam * dp
                r = roots(f - p_interp)
                sums = _polyfitL1_intpsign(n, r, [a, b])
                if norm(sums, Inf) < sumshistory && length(r) >= n + 1
                    break
                end
                gam = gam / 2
            end
            sumshistory = norm(sums, Inf)
            if sumshistory < tol / (b - a)
                break
            end
        end
        if ii == itwatson
            cheb_warn("CHEBFUN:POLYFIT:MAXITER",
                      "The maximum number of iterations was reach. Answer may not be accurate.")
        end
        p = p_interp
    end
    return p
end

# Integrate the Chebyshev U polynomials U_0, ..., U_n against sign(f - p),
# which changes sign at the roots r.  Returns a 1 x (n+1) row.
function _polyfitL1_intpsign(n, r, dom)
    a, b = dom[1], dom[2]
    x, w = legpts(n, [a, r[1]]; nargout = 2)
    xnew = 2 .* (x .- a) ./ (b - a) .- 1
    sums = rowmat(w) * _polyfitL1_clenshaw_vec_chebU(xnew, eye(n + 1))
    jj = 0
    for outer jj in 1:length(r)-1
        x, w = legpts(n, [r[jj], r[jj+1]]; nargout = 2)
        xnew = 2 .* (x .- a) ./ (b - a) .- 1
        sums = sums .+ ((-1)^jj) .* (rowmat(w) * _polyfitL1_clenshaw_vec_chebU(xnew, eye(n + 1)))
    end
    if length(r) > 1
        jj = jj + 1
        x, w = legpts(n, [r[jj], b]; nargout = 2)
        xnew = 2 .* (x .- a) ./ (b - a) .- 1
        sums = sums .+ ((-1)^jj) .* (rowmat(w) * _polyfitL1_clenshaw_vec_chebU(xnew, eye(n + 1)))
    end
    return sums
end

# Clenshaw's algorithm for evaluating a Chebyshev-U expansion with
# coefficients C at points X (vectorised).
function _polyfitL1_clenshaw_vec_chebU(x, c)
    x = repeat(vec(x), 1, size(c, 2))
    bk1 = zeros(size(x, 1), size(c, 2))
    bk2 = copy(bk1)
    e = ones(size(x, 1))
    x = 2 .* x
    n = size(c, 1) - 1
    for k in (n+1):-2:3
        bk2 = e * c[k:k, :] .+ x .* bk1 .- bk2
        bk1 = e * c[k-1:k-1, :] .+ x .* bk2 .- bk1
    end
    if isodd(n)
        bk1, bk2 = e * c[2:2, :] .+ x .* bk1 .- bk2, bk1
    end
    return e * c[1:1, :] .+ x .* bk1 .- bk2
end

"""
    range(f::ChebFun)
    range(f, dim)

Range `max(f) - min(f)` of a CHEBFUN over its domain (one value per column
for array-valued `f`).  `range(f, 2)` (for a column CHEBFUN) is the CHEBFUN
`max(f, [], 2) - min(f, [], 2)` across the columns.  `range(f, dim)` with
`dim >= 3` is `0*f`.
"""
function Base.range(f::AbstractChebfun, dim = nothing)
    # Trivial case:
    if _calc_isempty(f)
        return Float64[]
    end
    if dim === nothing
        if numColumns(f) > 1
            dim = 1
        else
            dim = 1 + _calc_first(f).isTransposed
        end
    end
    if dim >= 3
        return 0 * f
    end

    r = minandmax(f, nothing, dim)
    if r isa Tuple
        r = r[1]
    end
    if r isa AbstractArray{<:Number} || r isa Number
        r = diff(r; dims = 1)
        if _calc_first(f).isTransposed
            r = transpose(r)
        end
        return length(r) == 1 ? r[1] : r
    else
        if _calc_first(r).isTransposed
            return diff(extractColumns(r, 1:2), 1, 1)
        else
            return diff(extractColumns(r, 1:2), 1, 2)
        end
    end
end

"""
    r, p, k = residue(u::ChebFun, v::ChebFun)
    b, a = residue(r, p, k::ChebFun)

Partial-fraction expansion of the ratio `u / v` of two polynomial CHEBFUNs
(MATLAB `residue` applied to their polynomial coefficients): residues `r`,
poles `p` and the direct term `k` (a CHEBFUN).  With three arguments
(residues, poles and a CHEBFUN direct term `k`, which may be empty), converts
back to a numerator `b` and denominator `a` (CHEBFUNs).
"""
function residue(u::ChebFun, v::ChebFun)
    if numColumns(u) > 1 || numColumns(v) > 1
        cheb_error("CHEBFUN:CHEBFUN:residue:quasi",
                   "Residue does not support CHEBFUN objects with multiple columns.")
    end
    if length(u.funs) > 1 || length(v.funs) > 1
        cheb_error("CHEBFUN:CHEBFUN:residue:multipleFuns",
                   "Residue does not support CHEBFUNs consisting of multiple FUNs.")
    end
    if !mtrue(isfinite(u)) || !mtrue(isfinite(v))
        cheb_error("CHEBFUN:CHEBFUN:residue:inf",
                   "Residue does not support functions with nonzero exponents.")
    end
    b = poly(u)
    a = poly(v)
    coeffs, poles, k = residue(vec(b), vec(a))
    kk = k
    kc = chebfun(VecOp(x -> polyval(kk, x)), max(length(kk), 1), "vectorize")
    return coeffs, poles, kc
end
function residue(u::Union{Number,AbstractArray}, v::Union{Number,AbstractArray}, k::ChebFun)
    if (u isa AbstractMatrix && minimum(size(u)) > 1) || (v isa AbstractMatrix && minimum(size(v)) > 1)
        cheb_error("CHEBFUN:CHEBFUN:residue:quasi",
                   "Residue does not support CHEBFUN objects with multiple columns.")
    end
    if isempty(k)
        kk = [0.0]
    else
        if length(k.funs) > 1
            cheb_error("CHEBFUN:CHEBFUN:residue:multipleFuns",
                       "RESIDUE does not support CHEBFUNs with multiple FUNS.")
        end
        if !mtrue(isfinite(k))
            cheb_error("CHEBFUN:CHEBFUN:residue:inf",
                       "RESIDUE does not support functions which are unbounded.")
        end
        kk = vec(poly(k))
    end
    b, a = residue(vec(collect(u)), vec(collect(v)), kk)
    bc = chebfun(VecOp(x -> polyval(b, x)), max(length(b), 1), "vectorize")
    ac = chebfun(VecOp(x -> polyval(a, x)), max(length(a), 1), "vectorize")
    return bc, ac
end

"""
    x = find(f::ChebFun)
    x, idx = find(f; nargout=2)

Locations of the nonzeros of a CHEBFUN `f` which is zero except at a finite
set of points (e.g. `find(f == 1/2)`).  For array-valued `f`, use
`nargout = 2`: `x` are the locations and `idx` the column indices (for a row
CHEBFUN the two outputs are swapped).
"""
function find(f::ChebFun; nargout::Int = 1)
    # Trivial case:
    if isempty(f)
        return nargout == 1 ? Float64[] : (Float64[], Int[])
    end
    if size(f.funs[1], 2) > 1 && nargout < 2
        cheb_error("CHEBFUN:CHEBFUN:find:arrout",
                   "Use two output arguments for array-valued CHEBFUN objects.")
    end
    x = Float64[]
    idx = Int[]
    for j in 1:size(f.funs[1], 2)
        fj = size(f.funs[1], 2) == 1 ? f : extractColumns(f, j)
        for k in eachindex(fj.funs)
            if !iszero(fj.funs[k])
                cheb_error("CHEBFUN:CHEBFUN:find:infset", "Nonzero locations are not a finite set.")
            end
        end
        xnew = fj.domain[fj.pointValues[:, 1] .!= 0]   # Does all the real work.
        append!(x, xnew)
        append!(idx, fill(j, length(xnew)))
    end
    if nargout == 1
        return f.isTransposed ? permutedims(x) : x
    else
        return f.isTransposed ? (idx, x) : (x, idx)
    end
end

"""
    h = kron(f::ChebFun, g::ChebFun)
    h = kron(f, g, "op")

Kronecker product of two CHEBFUNs (or quasimatrices).  If `f` is a row and
`g` a column (or vice versa), the result is the CHEBFUN2 outer product.  With
`"op"` (or `"operator"`), a column `f` and a row `g` on the same domain give
the rank-1 operator `u -> f * integral(g u)` (an operatorBlock).
"""
function kron(f::AbstractChebfun, g::AbstractChebfun, varargin...)
    if _calc_isempty(f) || _calc_isempty(g)
        return _chebfun_multivariate_factories[].chebfun2()      # Return empty CHEBFUN2.
    end
    fDom = domain(f)
    gDom = domain(g)
    (length(fDom) <= 2 && length(gDom) <= 2) ||
        cheb_error("CHEBFUN:CHEBFUN:kron:breakpts",
                   "The two CHEBFUNs must be smooth and contain no break points.")
    mf, nf = size(f)
    mg, ng = size(g)
    ((mf == ng) && (nf == mg)) ||
        cheb_error("CHEBFUN:CHEBFUN:kron:sizes",
                   "Inconsistent sizes for the Kronecker product of CHEBFUNs.")
    if length(varargin) == 0
        if isinf(nf)
            return _chebfun_multivariate_factories[].chebfun2_outerProduct(g, f)
        else
            return _chebfun_multivariate_factories[].chebfun2_outerProduct(f, g)
        end
    elseif length(varargin) == 1
        (_calc_isstr(varargin[1]) && _calc_str(varargin[1]) in ("op", "operator")) ||
            cheb_error("CHEBFUN:CHEBFUN:kron:opts", "Unrecognized optional parameter.")
        all(fDom .== gDom) ||
            cheb_error("CHEBFUN:CHEBFUN:kron:domain",
                       "Domains must be identical for Kronecker products returning operators.")
        (_calc_numel(f) == 1 && _calc_numel(g) == 1) ||
            cheb_error("CHEBFUN:CHEBFUN:kron:quasimatrix",
                       "chebfun/kron with an operator output currently only supports " *
                       "array-valued chebfuns, not quasimatrices.")
        (isinf(mf) && isinf(ng)) ||
            cheb_error("CHEBFUN:CHEBFUN:kron:columnsAndRows",
                       "chebfun/kron with an operator output only supports inputs such " *
                       "that the first input is a column chebfun, and the second is a row chebfun.")
        return _chebfun_operator_factories[].operatorBlock_outer(f, g, fDom)
    else
        cheb_error("CHEBFUN:CHEBFUN:kron:nargin", "Too many input arguments.")
    end
end

"""
    M = diag(f::ChebFun)

The multiplication operator (operatorBlock) `u -> f .* u`.
"""
diag(f::ChebFun) = _chebfun_operator_factories[].operatorBlock_mult(f)

"""
    fzero(f::ChebFun)

No longer supported; throws an error.  Use `roots(f)`.
"""
fzero(f::AbstractChebfun, varargin...) =
    cheb_error("CHEBFUN:CHEBFUN:roots:deprecated",
               "FZERO(F) for CHEBFUN input F is no longer supported. Use ROOTS(F).")

"""
    n = normal(c::ChebFun)
    n = normal(c, "unit")

Normal vector to the curve `c` (a complex-valued CHEBFUN): the array-valued
CHEBFUN `[real(n) imag(n)]` with `n = -i c'`.  With `"unit"`, `n` is scaled
to unit L2 norm.
"""
function normal(c::ChebFun, unit = nothing)
    n = (-im) * diff(c)
    if unit !== nothing
        if _calc_isstr(unit) && _calc_str(unit) == "unit"
            nrmn = norm(n)
            if nrmn == 0
                cheb_error("CHEBFUN:CHEBFUN:normal:zero", "Normal vector is zero.")
            else
                n = n ./ nrmn
            end
        else
            cheb_error("CHEBFUN:CHEBFUN:normal:args", "Second argument is not recognised.")
        end
    end
    return [real(n) imag(n)]
end
