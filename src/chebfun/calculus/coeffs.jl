# Ports of @chebfun/chebcoeffs.m, chebpoly.m, trigcoeffs.m, legcoeffs.m,
# jaccoeffs.m

"""
    chebcoeffs(f::ChebFun)
    chebcoeffs(f, N)
    chebcoeffs(f, N, "kind", 2)

Chebyshev polynomial coefficients of a CHEBFUN.

`A = chebcoeffs(F, N)` returns the first `N` coefficients in the Chebyshev
series expansion of the CHEBFUN `F`, so that `F = A[1] T_0(x) + ... +
A[N] T_{N-1}(x)` (in "ascending" order, scaled to the domain of `F`).  If `F`
is smooth (one FUN), `N` may be omitted and defaults to `length(F)`.  For
array-valued `F` the result is an `N x m` matrix.

`chebcoeffs(F, N, "kind", 2)` gives the coefficients of the Chebyshev
expansion of the second kind (`"chebkind"` is accepted too).  A piecewise `F`
requires `N`; the coefficients are then computed by inner products with
Chebyshev polynomials.
"""
function chebcoeffs(f::AbstractChebfun, varargin...)
    # Trivial empty case:
    if _calc_isempty(f)
        return zeros(0, 0)
    end
    if _calc_numel(f) > 1
        cheb_error("CHEBFUN:CHEBFUN:chebcoeffs:quasia",
                   "CHEBCOEFFS does not support quasimatrices.")
    end

    # Parse the inputs:
    argin = Any[]
    N = nothing
    numFuns = length(f.funs)
    kind = 1
    args = collect(Any, varargin)
    while !isempty(args)
        if _calc_isstr(args[1]) && _calc_str(args[1]) in ("chebkind", "kind")
            kind = args[2]
            deleteat!(args, 1:2)
        else
            push!(argin, args[1])
            deleteat!(args, 1)
        end
    end
    if length(argin) > 0
        N = argin[1]
    end
    N = _isemptyval(N) ? nothing : N

    if numFuns != 1
        f = merge(f)
        numFuns = length(f.funs)
    end

    # Error checking:
    if N === nothing && numFuns > 1
        cheb_error("CHEBFUN:CHEBFUN:chebcoeffs:inputN",
                   "Input N is required for piecewise CHEBFUN objects.")
    end
    if N !== nothing && (!(N isa Number) || isnan(N))
        cheb_error("CHEBFUN:CHEBFUN:chebcoeffs:inputN", "Input N must be a scalar.")
    end
    if any(isinf, f.domain)
        cheb_error("CHEBFUN:CHEBFUN:chebcoeffs:infint",
                   "Infinite intervals are not supported here.")
    end

    if numFuns == 1
        # CHEBCOEFFS of a smooth piece:
        out = chebcoeffs(f.funs[1], N === nothing ? nothing : Int(N), kind)
    else
        N = Int(N)
        # Compute the coefficients via inner products:
        d = f.domain
        x = chebfun([d[1], d[end]], [d[1], d[end]])
        w = sqrt((x - d[1]) .* (d[end] - x))
        if kind == 1
            w = 1 ./ w
        end
        T = chebpoly(collect(0:(N-1)), [d[1], d[end]], kind)
        numCols = numColumns(f)
        out = zeros(N, numCols)
        for j in 1:numCols
            fjw = extractColumns(f, j) .* w
            ip = innerProduct(fjw, T)
            out = Matrix{promote_type(eltype(out), eltype(ip))}(out)
            out[:, j] = vec(ip)
        end
        if kind == 1
            out[1, :] = out[1, :] ./ 2
        end
        out = (2 / pi) .* out
    end
    return out
end

"""
    chebpoly(f::ChebFun, args...)

Deprecated: Chebyshev coefficients of `f` in descending order as a row,
`transpose(flipud(chebcoeffs(f, args...)))`.  Use `chebcoeffs` instead.  (The
top-level `chebpoly(n, ...)` with an integer `n` constructs Chebyshev
polynomials.)
"""
function chebpoly(f::AbstractChebfun, varargin...)
    cheb_warn("CHEBFUN:CHEBFUN:chebpoly:deprecated",
              "CHEBPOLY is deprecated. Please use CHEBCOEFFS instead.")
    warning_off("CHEBFUN:CHEBFUN:chebpoly:deprecated")
    return permutedims(flipud(_calc_colmat(chebcoeffs(f, varargin...))))
end

"""
    C = trigcoeffs(f::ChebFun)
    C = trigcoeffs(f, N)
    A, B = trigcoeffs(f, N; nargout=2)

Trigonometric Fourier coefficients of a CHEBFUN.

`C = trigcoeffs(F, N)` returns the `N` coefficients of the trigonometric
interpolant of `F` (in the order `-(N-1)/2 : (N-1)/2` for odd `N`, `-N/2 :
N/2-1` for even `N`), so that `F(x) = sum_k C[k] exp(i pi k (2x - a - b)/(b - a))`
on `[a, b]`.  `N` may be omitted only for a smooth periodic (trig-based) `F`.

With `nargout = 2`, returns the cosine and sine coefficients `A`, `B` such that
`F(x) = A[1] + sum_k (A[k+1] cos(k omega x) + B[k] sin(k omega x))`.
"""
function trigcoeffs(f::ChebFun, N = nothing; nargout::Int = 1)
    # Trivial empty case:
    if isempty(f)
        return nargout <= 1 ? nothing : (nothing, nothing)
    end

    numFuns = length(f.funs)
    if N === nothing
        if numFuns > 1
            cheb_error("CHEBFUN:CHEBFUN:trigcoeffs:inputN",
                       "Input N is required for piecewise CHEBFUN objects.")
        elseif !isPeriodicTech(f.funs[1])     # (isPeriodicTech(f) of @chebfun)
            cheb_error("CHEBFUN:CHEBFUN:trigcoeffs:chebfun",
                       "trigcoeffs(<chebfun>,N) is allowed but not trigcoeffs(<chebfun>).")
        else
            N = length(f)
        end
    end

    if N <= 0
        return nargout <= 1 ? nothing : (nothing, nothing)
    end

    # Error checking:
    if !(N isa Number) || isnan(N)
        cheb_error("CHEBFUN:CHEBFUN:trigcoeffs:inputN", "Input N must be a scalar.")
    end
    N = Int(N)
    if any(isinf, f.domain)
        cheb_error("CHEBFUN:CHEBFUN:trigcoeffs:infint",
                   "Infinite intervals are not supported here.")
    end

    numFuns = length(f.funs)
    if numFuns != 1
        f = merge(f)
        numFuns = length(f.funs)
    end

    d = f.domain[[1, end]]  # Domain of the function
    L = d[2] - d[1]         # Length of the domain

    if mod(N, 2) == 1
        modes = collect(-(N - 1) / 2:(N - 1) / 2)
    else
        modes = collect(-N / 2:N / 2 - 1)
    end

    if numFuns == 1
        # CHEBFUN is smooth: call the TRIGCOEFFS of the FUN.
        C = trigcoeffs(f.funs[1], N)
    else
        # Compute the coefficients via inner products.
        omega = 2 * pi / L
        x = chebfun(x -> x, d)
        numCols = numColumns(f)
        C = zeros(ComplexF64, N, numCols)
        fc = mat2cell(f)
        for j in 1:numCols
            coeffsIndex = 1
            for k in modes
                F = exp((-im * k * omega) .* x)
                I = fc[j] .* F
                C[coeffsIndex, j] = 1 / L * sum(I)
                coeffsIndex += 1
            end
        end
    end

    # Shift the coefficients to the domain [a, b]:
    change_variables = exp.(-im .* modes .* 2 .* pi .* (d[1] + L / 2) ./ L)
    C = C .* change_variables

    if nargout <= 1
        return C
    end

    # Return the cosine and sine coefficients:
    fisOdd = mod(N, 2) == 1
    if fisOdd
        zeroMode = div(N + 1, 2)
        A = [C[zeroMode:zeroMode, :]; (C[zeroMode-1:-1:1, :] + C[zeroMode+1:N, :])]
        B = im .* (C[zeroMode+1:N, :] - C[zeroMode-1:-1:1, :])
    else  # Non-symmetric case
        zeroMode = div(N, 2) + 1
        A = [C[zeroMode:zeroMode, :]; (C[zeroMode-1:-1:2, :] + C[zeroMode+1:N, :]); C[1:1, :]]
        B = im .* (C[zeroMode+1:N, :] - C[zeroMode-1:-1:2, :])
    end
    if isreal(f)
        A = real(A)
        B = real(B)
    end
    return A, B
end

"""
    legcoeffs(f::ChebFun)
    legcoeffs(f, N)

Legendre coefficients of a CHEBFUN: `F = A[1] P_0 + ... + A[N] P_{N-1}` with
the Legendre polynomials scaled to the domain of `F`.  For a piecewise `F`,
`N` is required.  An array-valued `F` gives an `N x m` matrix.
"""
function legcoeffs(f::AbstractChebfun, varargin...)
    if _calc_numel(f) > 1
        cheb_error("CHEBFUN:CHEBFUN:legcoeffs:quasi",
                   "LEGCOEFFS does not support quasimatrices.")
    end
    if length(f.funs) == 1
        return legcoeffs(f.funs[1], varargin...)
    else
        if length(varargin) < 1
            cheb_error("CHEBFUN:CHEBFUN:legcoeffs:n",
                       "Input is piecewise, so LEGCOEFFS() expects a second input argument.")
        end
        return _legcoeffs_legcoeffsPiecewise(f, varargin...)
    end
end

function _legcoeffs_legcoeffsPiecewise(f::ChebFun, n)
    n = Int(n)
    # Domain:
    a = f.domain[1]
    b = f.domain[end]
    # Legendre scaling:
    scl = 2 ./ (2 .* collect(0:n-1) .+ 1)

    isSimple = all(g -> g isa ClassicFun && g.onefun isa ChebTech, f.funs)

    if isSimple
        # Compute the integrals using Gauss-Legendre quadrature.
        out = zeros(n, numColumns(f))   # Initialise storage.
        for j in eachindex(f.funs)
            yfun = f.funs[j]              # jth fun.
            xdom = yfun.domain            # Subinterval j:
            zdom = 2 .* (xdom .- a) ./ (b - a) .- 1
            z, w = legpts(max(length(yfun), n), zdom; nargout = 2)
            w = vec(w)
            x = (z .+ 1) .* (b - a) ./ 2 .+ a
            vals = feval_mat(yfun, x)
            if eltype(vals) <: Complex
                out = Matrix{ComplexF64}(out)
            end
            out[1, :] = out[1, :] .+ vec(sum(w .* vals; dims = 1))
            if n > 1
                out[2, :] = out[2, :] .+ vec(sum((w .* z) .* vals; dims = 1))
            end
            Pm2 = ones(length(z))
            Pm1 = z
            for kk in 1:n-2
                P = (2 - 1 / (kk + 1)) .* Pm1 .* z .- (1 - 1 / (kk + 1)) .* Pm2
                Pm2 = Pm1
                Pm1 = P
                out[kk+2, :] = out[kk+2, :] .+ vec(sum((w .* P) .* vals; dims = 1))
            end
        end
    else
        Enorm = legpoly(collect(0:n-1), [a, b])
        out = transpose(Enorm) * f
    end

    # Scale:
    out = out ./ scl
    return out
end

"""
    jaccoeffs(f::ChebFun, n, a, b)
    jaccoeffs(f, a, b)            (smooth f: n = length(f))

Jacobi coefficients of a CHEBFUN: `F = C[1] P_0^{(a,b)} + ... + C[n]
P_{n-1}^{(a,b)}` with the Jacobi polynomials scaled to the domain of `F`.
Piecewise `F` require `n`.  `n = nothing` means `length(f)`.
"""
function jaccoeffs(f::AbstractChebfun, n, a = nothing, b = nothing)
    if length(_calc_first(f).funs) == 1 && b === nothing
        b = a
        a = n
        n = length(f)
    elseif _isemptyval(n)
        n = length(f)
    end
    n = Int(n)

    if _calc_numel(f) > 1
        cols = _calc_cols(f)
        outs = [colvec(jaccoeffs(cols[k], n, a, b)) for k in eachindex(cols)]
        return reduce(hcat, outs)
    end

    if a == 0 && b == 0
        return legcoeffs(f, n)
    elseif a == -0.5 && b == -0.5
        out = chebcoeffs(f, n, "kind", 1)
        nn = collect(0:(n-2))
        scl = [1; cumprod((nn .+ 0.5) ./ (nn .+ 1))]
        return out ./ scl
    elseif a == 0.5 && b == 0.5
        out = chebcoeffs(f, n, "kind", 2)
        nn = collect(0:(n-2))
        scl = [1; cumprod((nn .+ 1.5) ./ (nn .+ 1))]
        return collect(1:n) .* out ./ scl
    end

    if length(f.funs) == 1
        return jaccoeffs(f.funs[1], n, a, b)
    else
        Enorm = jacpoly(collect(0:n-1), a, b, f.domain)
        return Enorm \ f
    end
end
