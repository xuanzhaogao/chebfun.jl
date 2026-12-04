# Port of @chebfun/chebpade.m: Chebyshev-Pade approximation.

"""
    r = chebpade(F, m, n)
    p, q, r = chebpade(F, m, n; nargout=3)
    ... = chebpade(F, m, n, type)          (type = "clenshawlord" or "maehly")
    ... = chebpade(F, m, n, type, K) / chebpade(F, m, n, K)

Port of @chebfun/chebpade.m: polynomials `p`, `q` of degrees `m`, `n` such
that `p/q` is the type (m, n) Chebyshev-Pade approximation of type
Clenshaw-Lord (default) or Maehly (a linearized version of the Chebyshev-Pade
conditions) to the chebfun `F`.  `r` is a function evaluating `p/q`.  With a
number `K`, only the K-th partial sum of the Chebyshev expansion of `F` is
used.  As in MATLAB, a single output (`nargout <= 1`) is the function `r`;
`nargout = 2, 3` give `(p, q)` and `(p, q, r)`.

References: K. O. Geddes, SIAM J. Numer. Anal. 18 (1981); H. J. Maehly (1960).
"""
function chebpade(F, m, varargin...; nargout::Int = 1)
    nargin = 2 + length(varargin)
    local n, M, type
    # Parse the inputs.
    if nargin == 2       # CHEBPADE(F, M)
        M = -1
        type = "clenshawlord"
        n = 0
    elseif nargin == 3   # CHEBPADE(F, M, N)
        M = -1
        type = "clenshawlord"
        n = varargin[1]
        if !(n isa Number)
            n = 0
        end
    elseif nargin == 4   # CHEBPADE(F, M, N, TYPE) or CHEBPADE(F, M, N, K)
        n = varargin[1]
        if varargin[2] isa Number
            M = varargin[2]
            type = "clenshawlord"
        elseif varargin[2] isa AbstractString || varargin[2] isa Symbol
            M = -1
            type = String(varargin[2])
            if !(lowercase(type) == "clenshawlord" || lowercase(type) == "maehly")
                cheb_error("CHEBFUN:CHEBFUN:chebpade:inputParameters",
                           "Unrecognized sequence of input parameters.")
            end
        end
    elseif nargin == 5   # CHEBPADE(F, M, N, TYPE, K) or CHEBPADE(F, M, N, K, TYPE)
        n = varargin[1]
        if varargin[2] isa Number && (varargin[3] isa AbstractString || varargin[3] isa Symbol)
            M = varargin[2]
            type = String(varargin[3])
        elseif (varargin[2] isa AbstractString || varargin[2] isa Symbol) && varargin[3] isa Number
            M = varargin[3]
            type = String(varargin[2])
        else
            cheb_error("CHEBFUN:CHEBFUN:chebpade:inputParameters",
                       "Unrecognized sequence of input parameters.")
        end
    else
        cheb_error("CHEBFUN:CHEBFUN:chebpade:tooManyArgs", "Too many arguments.")
    end
    m = Int(m)
    n = Int(n)
    M = Int(M)

    if issing(F)
        cheb_error("CHEBFUN:chebpade:singularFunction",
                   "CHEBPADE does not currently support functions with singularities.")
    end

    # Compute the Chebyshev-Pade approximation of choice.
    if type == "clenshawlord"
        p, q, r_handle = _chebpade_ClenshawLord(F, m, n, M)
    elseif type == "maehly"
        p, q, r_handle = _chebpade_Maehly(F, m, n)
    else
        cheb_error("CHEBFUN:CHEBFUN:chebpade:type",
                   "Approximation type must be either ''clenshawlord'' or ''maehly''.")
    end

    # Deal with transposed CHEBFUNs.
    if F.isTransposed
        p = transpose(p)
        q = transpose(q)
    end

    # Return the output:
    nargout <= 1 && return r_handle
    nargout <= 3 || cheb_error("CHEBFUN:CHEBFUN:chebpade:nargout",
                               "Incorrect number of output arguments.")
    return (p, q, r_handle)[1:nargout]
end

# MATLAB sum of a vector (sequential accumulation).
function _chebpade_sum(v)
    s = zero(eltype(v))
    for x in v
        s += x
    end
    return s
end

# ---------------------------------------------------- Clenshaw-Lord approximation.
function _chebpade_ClenshawLord(F, m, n, M)
    # Temporary degree variable in case m < n.
    l = max(m, n)

    # Limit to fixed number of coefficients if specified.
    if M >= 0
        F0 = F
        F = chebfun(VecOp(x -> feval(F0, x)), F.domain[[1, end]], M + 1)
    elseif length(F.funs) > 1
        cheb_error("CHEBFUN:CHEBFUN:chebpade:chebpadeClenshawLord:multipleFuns",
                   "For a function with multiple funs, the number of coefficients to be considered should be specified.")
    end

    # Get the Chebyshev coefficients and pad if necessary.
    c = vec(chebcoeffs(F, length(F)))
    if length(F) < m + 2 * n + 1
        # Using random values appears to be more stable than using zeros?
        c = [c; eps() * randn(m + 2 * n + 1 - length(F))]
    end
    c = copy(c)
    c[1] = 2 * c[1]

    # Set up and solve Hankel system for denominator Laurent-Pade coefficients.
    top = c[abs.(collect(m-n+1:m)).+1]    # Top row of Hankel system.
    bot = c[collect(m:m+n-1).+1]          # Bottom row of Hankel system.
    rhs = c[collect(m+1:m+n).+1]          # RHS of Hankel system.

    beta = [one(eltype(c))]
    if n > 0
        beta = reverse([(-hankel(top, bot)) \ rhs; 1])
    end

    # Use convolution to compute numerator Laurent-Pade coefficients.
    c[1] = c[1] / 2
    alpha = mconv(c[1:l+1], beta)
    alpha = alpha[1:l+1]

    # Compute numerator Chebyshev-Pade coefficients.
    T = promote_type(eltype(alpha), eltype(beta))
    pk = zeros(T, m + 1)
    D = zeros(T, l + 1, l + 1)
    D[1:l+1, 1:n+1] = alpha .* transpose(beta)

    pk[1] = _chebpade_sum(diag(D))
    for k in 1:m
        pk[k+1] = _chebpade_sum([diag(D, k); diag(D, -k)])
    end

    # Compute denominator Chebyshev-Pade coefficients.
    qk = zeros(eltype(beta), n + 1)
    for k in 1:n+1
        u = beta[1:n+2-k]
        v = beta[k:end]
        qk[k] = transpose(u) * v
    end

    # Normalize the coefficients.
    pk = pk / qk[1]
    qk = 2 * qk / qk[1]
    qk[1] = 1

    # Form the outputs.
    p = chebfun(pk, F.domain[[1, end]], "coeffs")
    q = chebfun(qk, F.domain[[1, end]], "coeffs")
    r_handle = x -> feval(p, x) ./ feval(q, x)
    return p, q, r_handle
end

# ------------------------------------------------------------ Maehly approximation.
function _chebpade_Maehly(F, m, n)
    # Tolerance for determining negligible singular values.
    tol = 1e-10

    # Get the Chebyshev coefficients and pad if necessary.
    a = vec(chebcoeffs(F, length(F)))
    if length(F) < m + 2 * n + 1
        # Using random values appears to be more stable than using zeros?
        cheb_warn("CHEBFUN:CHEBFUN:chebpade:chebpadeMaehly:notEnoughCoeffs",
                  "Not enough coefficients given for type [$(m)/$(n)] approximation.  Assuming remainder are noise.")
        a = [a; eps() * randn(m + 2 * n + 1 - length(F))]
    end

    # Form matrix for computing denominator coefficients.
    row = collect(1:n)
    col = collect(m+1:m+n)
    D = a[col .+ transpose(row) .+ 1] + a[abs.(col .- transpose(row)) .+ 1]
    if n > m
        D = D + a[1] * diagm(m => ones(n - m))
    end

    # Solve system for denominator coefficients.
    if n > 0 && count(>(tol), svdvals(D)) < minimum(size(D))   # rank(D, tol) < min(size(D))
        # If system matrix is singular, reduce degrees first and try again.
        if m > 1
            p, q, r_handle = chebpade(F, m - 1, n, "maehly"; nargout = 3)
            cheb_warn("CHEBFUN:CHEBFUN:chebpade:chebpadeMaehly:singularGoingLeft",
                      "Singular matrix encountered. Computing [$(m - 1)/$(n)] approximant.")
        elseif n > 1
            p, q, r_handle = chebpade(F, m, n - 1, "maehly"; nargout = 3)
            cheb_warn("CHEBFUN:CHEBFUN:chebpade:chebpadeMaehly:singularGoingUp",
                      "Singular matrix encountered. Computing [$(m)/$(n - 1)] approximant.")
        else
            cheb_error("CHEBFUN:CHEBFUN:chebpade:chepadeMaehly:singularFail",
                       "Singular matrix encountered.  Cannot compute [1/1] approximation.")
        end
        return p, q, r_handle
    else
        # Otherwise, solve for the denominator coefficients.
        qk = n == 0 ? [one(eltype(a))] : [1; -(D \ (2 * a[m+2:m+n+1]))]
    end

    # Compute numerator coefficients.  (In MATLAB, a(idx) with a 1 x n index
    # matrix gives a column when m == 1, which is then transposed back; Julia
    # indexing keeps the shape of the index, so no transpose is needed.)
    col = collect(1:m)
    B = a[col .+ transpose(row) .+ 1] + a[abs.(col .- transpose(row)) .+ 1]
    mask = 1:(m+1):min(m, n)*(m+1)
    B[mask] = B[mask] .+ a[1]

    B = [transpose(a[2:n+1]); B]

    if isempty(B)
        pk = qk[1] * a[1:m+1]
    else
        pk = 0.5 * B * qk[2:n+1] + qk[1] * a[1:m+1]
    end

    # Form the outputs.
    p = chebfun(pk, F.domain[[1, end]], "coeffs")
    q = chebfun(qk, F.domain[[1, end]], "coeffs")
    r_handle = x -> feval(p, x) ./ feval(q, x)
    return p, q, r_handle
end
