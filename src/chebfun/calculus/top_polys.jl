# Ports of the top-level chebpoly.m, legpoly.m, jacpoly.m, hermpoly.m,
# lagpoly.m, ultrapoly.m and trigpoly.m (classical orthogonal polynomials as
# CHEBFUNs).
#
# Orientation: MATLAB returns one column per entry of N, and a row chebfun
# (transpose) when N is a column vector (size(N, 1) > 1).  In Julia a `Vector`
# (or range) N is the usual MATLAB row vector; pass an n x 1 `Matrix` (e.g.
# `reshape(1:10, :, 1)`) for MATLAB's column-vector N.

# MATLAB `size(n, 1) > 1` for the degree input N.
_chebpoly_iscolumn(n) = n isa AbstractMatrix && size(n, 1) > 1

# MATLAB `max(n)` for a scalar or vector N (as an Int: N holds integers).
_chebpoly_maxdeg(n) = Int(n isa Number ? n : mmaximum(vec(collect(n))))

# MATLAB `n + 1` as a vector of column/row indices.
_chebpoly_idx(n) = Int.(vec(collect(n))) .+ 1

# Port of ultraS.convertmat(N, 0, 0) (= ultraS.spconvert(N, 0) * speye(N)):
# the sparse conversion matrix from Chebyshev T (C^(0)) coefficients to
# Chebyshev U (C^(1)) coefficients.  (ultraS belongs to the chebop component,
# which is not ported yet.)
function _chebpoly_convertmat(N::Int)
    # spdiags([1 0 ; .5 0 ; dg -dg], [0 2], N, N) with dg = .5*ones(N-2, 1):
    d0 = [1.0; fill(0.5, max(N - 1, 0))][1:N]
    d2 = fill(-0.5, max(N - 2, 0))
    T = N > 2 ? spdiagm(N, N, 0 => d0, 2 => d2) : spdiagm(N, N, 0 => d0)
    return T * sparse(1.0I, N, N)
end

"""
    f = chebpoly(n)
    f = chebpoly(n, d)
    f = chebpoly(n, kind)
    f = chebpoly(n, d, kind)

Port of the top-level chebpoly.m: Chebyshev polynomials.

`chebpoly(N)` returns the CHEBFUN corresponding to the Chebyshev polynomials
`T_N(x)` on [-1,1], where `N` may be a vector of nonnegative integers (one
column per entry; a MATLAB column vector `N`, i.e. an n x 1 `Matrix`, gives a
row CHEBFUN).

`chebpoly(N, D)`, where `D` is an interval or a domain, gives the same result
scaled accordingly.

`chebpoly(N, KIND)` or `chebpoly(N, D, KIND)` returns Chebyshev polynomials of
the 1st kind, `T_N(x)`, when `KIND = 1`, and Chebyshev polynomials of the 2nd
kind, `U_N(x)`, when `KIND = 2`.

(`chebpoly(f::ChebFun, ...)` is the deprecated @chebfun method returning
Chebyshev coefficients; see `chebcoeffs`.)

See also `legpoly`, `trigpoly`, `chebpts`.
"""
function chebpoly(n::Union{Real,AbstractArray}, varargin...)
    nargin = 1 + length(varargin)
    nargin > 3 && cheb_error("CHEBFUN:chebpoly:nargin", "Too many input arguments.")
    d = nargin >= 2 ? varargin[1] : nothing
    kind = nargin >= 3 ? varargin[2] : nothing

    # Defaults:
    defaultKind = 1

    # Parse input
    if any(x -> x < 0, n) || any(x -> mod(x, 1) != 0, n)
        cheb_error("CHEBFUN:chebpoly:integern",
                   "The first argument must be a vector of nonnegative integers.")
    end

    if nargin == 1
        d = chebfunpref().domain
        kind = defaultKind
    elseif nargin == 2
        if length(d) > 1
            kind = defaultKind
        else
            kind = d isa AbstractArray ? d[1] : d
            d = chebfunpref().domain
        end
    end
    d = floatvec(d)

    if !(kind == 1 || kind == 2)
        cheb_error("CHEBFUN:chebpoly:kind",
                   "CHEBPOLY(N, KIND) only supports KIND = 1 or KIND = 2.")
    end

    # Cannot handle unbounded domains:
    if any(isinf, d)
        cheb_error("CHEBFUN:chebpoly:infdomain",
                   "Chebyshev polynomials are not defined over an unbounded domain.")
    end

    # Construct the Chebyshev coefficients:
    N = _chebpoly_maxdeg(n) + 1
    # c = eye(N); % c = c(:,n+1); % Replaced by the below. See Issue #2438.
    # Code below does the same as above without forming the NxN identity matrix.
    M = length(n)
    c = zeros(N, M)
    c[_chebpoly_idx(n), :] = Matrix{Float64}(I, M, M)

    # 2nd-kind polynomials:
    if kind == 2
        # Use the recurrence relation from ultraS to map from Chebyshev U to T.
        c = _chebpoly_convertmat(N) \ c
    end

    # Construct a CHEBFUN from the coefficients:
    f = chebfun(c, d[[1, end]], "coeffs")

    # Introduce interior breakpoints:
    if length(d) > 2
        f = restrict(f, d)
    end

    # Transpose if required:
    if _chebpoly_iscolumn(n)
        f = transpose(f)
    end

    return f
end

# MATLAB ischar / strncmp helpers for the option strings of legpoly.
_legpoly_ischar(s) = s isa AbstractString || s isa Symbol

"""
    p = legpoly(n)
    p = legpoly(n, d)
    p = legpoly(n, d, "norm")      /   legpoly(n, "norm")
    p = legpoly(n, d, normalize, method)

Port of legpoly.m: Legendre polynomials.

`legpoly(N)` computes a CHEBFUN of the Legendre polynomial of degree `N` on the
interval [-1,1].  `N` can be a vector of integers, in which case the output is
an array-valued CHEBFUN.

`legpoly(N, D)` computes the Legendre polynomials as above, but on the interval
given by the domain `D`, which must be bounded.

`legpoly(N, D, "norm")` or `legpoly(N, "norm")` normalises so that
`integral(P(:,j).*P(:,k)) = delta_{j,k}`.

For `N <= 1000` LEGPOLY uses a weighted QR factorisation of a 2*(N+1) x
2*(N+1) Chebyshev Vandermonde matrix.  For scalar `N > 1000` (or a short
vector) it uses the LEG2CHEB method and for a vector of `N` with any entry >
1000 it uses the standard recurrence relation.  This default can be
overwritten by passing a fourth input `legpoly(N, D, NORM, METHOD)`, where
`METHOD` is 1, 2, or 3 respectively.  (A `nothing` / empty argument is MATLAB's
`[]` placeholder; `NORM` may be 0/1 or a string starting with "norm".)

See also `chebpoly`, `legpts`, `leg2cheb`.
"""
function legpoly(n::Union{Real,AbstractArray}, varargin...)
    nargin = 1 + length(varargin)
    nargin > 4 && cheb_error("CHEBFUN:legpoly:nargin", "Too many input arguments.")
    dom = nargin >= 2 ? varargin[1] : nothing
    normalize = nargin >= 3 ? varargin[2] : nothing
    method = nargin >= 4 ? varargin[3] : nothing

    # Parse input:
    methodIsSet = false
    if isempty(n)
        return chebfun()
    end
    if nargin < 2 || _isemptyval(dom)
        dom = [-1.0, 1.0]
    end
    if nargin < 3 || _isemptyval(normalize)
        normalize = 0
    end
    if _legpoly_ischar(dom)
        if nargin == 3
            method = normalize
            if !_isemptyval(method)
                methodIsSet = true
            end
        end
        normalize = dom
        dom = [-1.0, 1.0]
    end
    if _legpoly_ischar(normalize) && length(String(normalize)) >= 4 &&
       String(normalize)[1:4] == "norm"
        normalize = 1
    elseif _legpoly_ischar(normalize)
        normalize = 0
    end
    if nargin == 4 && !_isemptyval(method)
        methodIsSet = true
    end
    normalize = mtrue(normalize)
    dom = floatvec(dom)

    # Unbounded domains aren't supported/defined.
    if any(isinf, dom)
        cheb_error("CHEBFUN:legpoly:infdomain",
                   "Legendre polynomials are not defined over an unbounded domain.")
    end

    # Force a CHEBTECH basis.
    defaultPref = chebfunpref()
    pref = defaultPref
    if !(pref.tech <: ChebTech)
        pref.tech = ChebTech2
    end

    # Useful values:
    nv = Int.(vec(collect(n)))
    nMax = maximum(nv)
    nMax1 = nMax + 1
    domIn = dom
    dom = dom[[1, end]]

    # Determine which method:
    if !methodIsSet && nMax > 1000
        # Use LEG2CHEB():
        method = 3
    elseif !methodIsSet
        # Use QR orthogonalization of Chebyshev polynomials for moderate nmax.
        method = 2
    end

    # If the user wants most of the Legendre polynomials then it is faster to use
    # the recurrence: TODO: "most" is most than 20% of the [0:nMax]. Should this
    # percentage vary with nMax?
    if !methodIsSet && method == 3 && nMax < 5000 && length(nv) > nMax / 5
        method = 1   # Do not go above 5000 with the recurrence.
    end

    if method == 1      # Recurrence

        aa = munique(nv)                        # [aa, bb, cc] = unique(n)
        cc = [findfirst(==(v), aa) for v in nv]
        P = zeros(nMax1, length(nv))            # Initialise storage
        x = chebpts(nMax1, 2)                   # Chebyshev points
        L0 = ones(nMax1); L1 = x                # P_0 and P_1
        ind = 1                                 # Initialise counter
        for k in 2:nMax+2                       # The recurrence relation (k = degree)
            if aa[ind] == k - 2
                if normalize
                    invnrm = sqrt((2 * k - 3) / (dom[2] - dom[1]))
                    P[:, ind] = L0 * invnrm
                else
                    P[:, ind] = L0
                end
                ind = ind + 1
            end
            tmp = L1
            L1 = (2 - 1 / k) .* x .* L1 .- (1 - 1 / k) .* L0
            L0 = tmp
        end
        C = vals2coeffs(ChebTech2, P[:, cc])    # Convert to coefficients

    elseif method == 2  # QR

        pts = 2 * nMax1                         # Expand on Chebyshev grid of twice the size
        _, w = chebpts(pts, 2; nargout = 2)     # Grab the Clenshaw-Curtis weights
        theta = pi .* collect(pts-1:-1:0) ./ (pts - 1)
        A = cos.(theta .* transpose(collect(0:nMax)))   # Vandemonde-type matrix
        sw = sqrt.(vec(w))                      # D = spdiags(sqrt(w(:)), 0, pts, pts)
        F = qr(sw .* A)                         # Weighted QR:  [Q, ~] = qr(D*A, 0)
        Q = Matrix(F.Q)
        P = (1 ./ sw) .* Q                      # P = Dinv*Q
        idx = nv .+ 1
        if normalize
            PP = P[:, idx] .* transpose(sqrt(2 / (dom[2] - dom[1])) .* sign.(P[end, idx]))
        else
            PP = P[:, idx] .* transpose(1 ./ P[end, idx])
        end
        C = vals2coeffs(ChebTech2, PP)          # Convert to coefficients
        C = C[1:nMax1, :]                       # Trim coefficients > nMax

    elseif method == 3  # LEG2CHEB

        c_leg = zeros(nMax + 1, length(nv))
        c_leg[nv .+ 1, :] = Matrix{Float64}(I, length(nv), length(nv))   # Legendre coefficients
        if normalize
            C = leg2cheb(c_leg, "norm")         # Chebyshev coefficients
        else
            C = leg2cheb(c_leg)                 # Chebyshev coefficients
        end

    else
        cheb_error("CHEBFUN:legpoly:method", "Unknown METHOD (must be 1, 2, or 3).")
    end

    # Construct CHEBFUN from coeffs:
    p = chebfun(C, dom, pref, "coeffs")

    if length(domIn) > 2
        p = restrict(p, domIn)
    end

    # Adjust orientation:
    if _chebpoly_iscolumn(n)
        p = transpose(p)
    end

    return p
end

"""
    p = jacpoly(n, alpha, beta)
    p = jacpoly(n, alpha, beta, dom)

Port of jacpoly.m: Jacobi polynomials.

`jacpoly(N, ALPHA, BETA)` computes a CHEBFUN of the Jacobi polynomial of degree
`N` with parameters `ALPHA` and `BETA`, where the Jacobi weight function is
defined by `w(x) = (1-x)^ALPHA*(1+x)^BETA`.  `N` may be a vector of integers.

Normalization is chosen to be consistent with the formulas in [1, §18].  In
particular, `feval(P, 1) = (ALPHA+1)_n/n!`, where `()_n` is the Pochhammer
notation for the rising factorial [1, (5.2.5)].

`jacpoly(N, ALPHA, BETA, DOM)` computes the Jacobi polynomials as above, but on
the interval given by the domain `DOM`, which must be bounded.

`P` is computed by converting Jacobi coefficients to Chebyshev coefficients
(`jac2cheb`).

References:
 [1] F.W.J. Olver et al., editors. NIST Handbook of Mathematical Functions.
 Cambridge University Press, New York, NY, 2010.

See also `legpoly`, `chebpoly`, `ultrapoly`.
"""
function jacpoly(n::Union{Real,AbstractArray}, a = nothing, b = nothing, dom = [-1.0, 1.0])
    # Parse inputs:
    if a === nothing || b === nothing
        cheb_error("CHEBFUN:jacpoly:inputs", "JACPOLY() requires at least 3 inputs.")
    end
    dom = floatvec(dom)
    # Unbounded domains aren't supported/defined.
    if any(isinf, dom)
        cheb_error("CHEBFUN:jacpoly:infdomain",
                   "Jacobi polynomials are not defined over an unbounded domain.")
    end

    # Force a CHEBTECH basis.
    defaultPref = chebfunpref()
    pref = defaultPref
    if !(pref.tech <: ChebTech)
        pref.tech = ChebTech2
    end

    # Construct the Jacobi coefficients:
    N = _chebpoly_maxdeg(n) + 1
    c = Matrix{Float64}(I, N, N)
    c = jac2cheb(c[:, _chebpoly_idx(n)], a, b)

    # Construct a CHEBFUN from the coefficients:
    p = chebfun(c, dom[[1, end]], "coeffs")
    p = restrict(p, dom)

    # Adjust orientation:
    if _chebpoly_iscolumn(n)
        p = transpose(p)
    end

    return p
end

"""
    H = hermpoly(n)
    H = hermpoly(n, "prob")

Port of hermpoly.m: Hermite polynomial of degree `n`.

`hermpoly(N)` returns the CHEBFUN corresponding to the "physicist"-type
Hermite polynomials `H_N(x)` on [-inf,inf] (orthogonal with respect to the
weight `exp(-x.^2)`).  `N` may be a vector of positive integers.

`hermpoly(N, "prob")` normalises instead by the probabilist's definition (with
weight `exp(-x.^2/2)`), which gives rise to monic polynomials.

Note, this is currently just a toy to play with the construction of Hermite
polynomials using a combination of Chebfun's barycentric, mapping, and
'blowup' technologies.

See also `chebpoly`, `legpoly`, `jacpoly`, `lagpoly`.
"""
function hermpoly(n::Union{Real,AbstractArray}, type = "phys")
    if lowercase(String(type)) == "prob"
        normtype = 1
    else
        normtype = 2
    end

    x = chebfun(x -> x, [-Inf, Inf])            # X
    H = chebfun(x -> 1 + 0 * x, [-Inf, Inf])    # H_0(x)

    if normtype == 1    # Probabilist type
        H = [H x]       # H_1(x)
        for k in 2:_chebpoly_maxdeg(n)          # Recurrence relation
            Hk = x .* H[:, k] - (k - 1) * H[:, k-1]
            H = [H Hk]
        end
    else                # Physicist type
        H = [H (2 * x)] # H_1(x)
        for k in 2:_chebpoly_maxdeg(n)          # Recurrence relation
            Hk = 2 .* x .* H[:, k] - 2 * (k - 1) * H[:, k-1]
            H = [H Hk]
        end
    end

    # Take only the ones we want:
    H = n isa Number ? H[:, Int(n) + 1] : H[:, _chebpoly_idx(n)]

    return H
end

"""
    L = lagpoly(n)
    L = lagpoly(n, alpha)

Port of lagpoly.m: CHEBFUN representation of Laguerre polynomials.

`lagpoly(N)` returns the CHEBFUN corresponding to the Laguerre polynomials
`L_N(x)` on [0,inf].  `N` may be a vector of positive integers.

`lagpoly(N, ALPHA)` is the same but for the generalized Laguerre polynomials
`L^{(ALPHA)}_N(x)`.

Note, this is currently just a toy to play with the construction of Laguerre
polynomials using a combination of Chebfun's barycentric, mapping, and
'blowup' technologies.

See also `chebpoly`, `legpoly`, `jacpoly`, `hermpoly`.
"""
function lagpoly(n::Union{Real,AbstractArray}, alp = 0)
    dom = [0.0, Inf]

    if !(alp isa Number) || !isreal(alp)
        cheb_error("CHEBFUN:chebfun:lapoly:alp", "ALP must be a real-valued scalar")
    end
    alp = float(real(alp))

    x = chebfun(x -> x, dom)                            # X on [0, inf]
    L = chebfun(x -> 1 + 0 * x, dom)                    # L_0(x)
    L = [L chebfun(x -> 1 + alp - x, dom)]              # L_1(x)

    for k in 2:_chebpoly_maxdeg(n)  # Recurrence relation
        Lk = ((2 + (alp - 1 - x) / k) .* L[:, k] - (1 + (alp - 1) / k) * L[:, k-1])
        L = [L Lk]
    end

    # Take only the ones we want:
    L = n isa Number ? L[:, Int(n) + 1] : L[:, _chebpoly_idx(n)]

    return L
end

"""
    p = ultrapoly(n, lam)
    p = ultrapoly(n, lam, dom)

Port of ultrapoly.m: ultraspherical polynomials.

`ultrapoly(N, LAM)` computes a CHEBFUN of the ultraspherical polynomial of
degree `N` with parameter `LAM`, where the weight function is defined by
`w(x) = (1-x^2)^(LAM-.5)`.  `N` may be a vector of integers.  `LAM` must be
positive.

Normalization is chosen to be consistent with the formulas in [1, §18].  In
particular, `feval(P, 1) = (2*LAM)_n/n!` and `feval(P, 0) = (-1)^n(LAM)_n/n!`,
where `()_n` is the Pochhammer notation for the rising factorial [1, (5.2.5)].

`ultrapoly(N, LAM, DOM)` computes the ultraspherical polynomials as above, but
on the interval given by the domain `DOM`, which must be bounded.

`P` is computed by scaling the Jacobi (LAM-1/2, LAM-1/2) coefficients and
converting them to Chebyshev coefficients (`jac2cheb`).  `LAM = 1/2` and
`LAM = 1` call `legpoly` and `chebpoly(N, DOM, 2)`.

References:
 [1] F.W.J. Olver et al., editors. NIST Handbook of Mathematical Functions.
 Cambridge University Press, New York, NY, 2010.

See also `legpoly`, `chebpoly`, `jacpoly`.
"""
function ultrapoly(n::Union{Real,AbstractArray}, lam = nothing, dom = [-1.0, 1.0])
    # Parse inputs:
    if lam === nothing
        cheb_error("CHEBFUN:ultrapoly:inputs", "ULTRAPOLY() requires at least 2 inputs.")
    end
    dom = floatvec(dom)
    # Unbounded domains aren't supported/defined.
    if any(isinf, dom)
        cheb_error("CHEBFUN:ultrapoly:infdomain",
                   "Ultraspherical polynomials are not defined over an unbounded domain.")
    end
    if lam <= 0
        cheb_error("CHEBFUN:ultrapoly:infdomain",
                   "Ultraspherical polynomials are not defined for LAMBDA <= 0.")
    end

    if lam == 0.5
        # Equivalent to LEGPOLY:
        return legpoly(n, dom)
    elseif lam == 1
        # Equivalent to CHEBPOLY of 2nd kind:
        return chebpoly(n, dom, 2)
    end
    lam = float(lam)

    # Force a CHEBTECH basis.
    defaultPref = chebfunpref()
    pref = defaultPref
    if !(pref.tech <: ChebTech)
        pref.tech = ChebTech2
    end

    # Construct the ultraspherical coefficients:
    nn = collect(0:_chebpoly_maxdeg(n))
    scl = gamma(lam + 0.5) / gamma(2 * lam) .*
          exp.(loggamma.(2 * lam .+ nn) .- loggamma.(lam .+ nn .+ 0.5))
    c = diagm(scl)
    c = jac2cheb(c[:, _chebpoly_idx(n)], lam - 0.5, lam - 0.5)

    # Construct CHEBFUN from coeffs:
    p = chebfun(c, dom[[1, end]], pref, "coeffs")
    p = restrict(p, dom)

    # Adjust orientation:
    if _chebpoly_iscolumn(n)
        p = transpose(p)
    end

    return p
end

"""
    f = trigpoly(n)
    f = trigpoly(n, d)

Port of trigpoly.m: trigonometric polynomial in complex exponential form.

`trigpoly(N)` returns the degree `N` trigonometric polynomial
`exp(1i*pi*N*x)` on [-1,1], where `N` may be a vector of integers.

`trigpoly(N, D)`, where `D` is an interval or a domain, gives the same result
scaled accordingly.

See also `chebpoly`, `legpoly`, `trigpts`.
"""
function trigpoly(n::Union{Real,AbstractArray}, d = nothing)
    # Parse input
    if any(x -> mod(x, 1) != 0, n)
        cheb_error("CHEBFUN:trigpoly:integern",
                   "The first argument must be a vector of integers.")
    end

    if d === nothing
        d = chebfunpref().domain
    end
    d = floatvec(d)

    # Cannot handle unbounded domains:
    if any(isinf, d)
        cheb_error("CHEBFUN:trigpoly:infdomain",
                   "Trigonometric polynomial construction is not allowed on unbounded domain.")
    end

    # Cannot handle interior breakpoints:
    if length(d) > 2
        cheb_error("CHEBFUN:trigpoly:breakpoints",
                   "Trigonometric polynomials can not be constructed on domains with break points.")
    end

    # Construct the trigonometric Fourier coefficients:
    nv = Int.(vec(collect(n)))
    N = maximum(abs.(nv)) + 1
    c = zeros(2 * N - 1, length(nv))
    for k in 1:length(nv)
        c[N - nv[k], k] = 1
    end

    # Construct a CHEBFUN from the coefficients:
    f = chebfun(c, d[[1, end]], "periodic", "coeffs")

    # Transpose if required:
    if _chebpoly_iscolumn(n)
        f = transpose(f)
    end

    return f
end

export chebpoly, legpoly, jacpoly, hermpoly, lagpoly, ultrapoly, trigpoly
