# Port of @chebfun2/poisson.m (fast Poisson solver on a rectangle) and of the
# top-level randnfun2.m.

"""
    u = chebfun2_poisson(f)
    u = chebfun2_poisson(f, g)
    u = chebfun2_poisson(f, g, n)
    u = chebfun2_poisson(f, g, m, n)
    u = chebfun2_poisson(f, g, n, method)
    u = chebfun2_poisson(f, g, m, n, method)

Fast Poisson solver for the rectangle (port of the static method
chebfun2.poisson): solves laplacian(u) = f on the domain of f with Dirichlet
boundary conditions u = g (default 0; g a number, a function or a CHEBFUN2).
With discretization sizes m x n the equation is discretized in a C^(3/2)
ultraspherical basis, A X + X A = F, and solved by ADI ("adi"), factored ADI
("fadi") or the Bartels-Stewart algorithm ("bartelsStewart"); otherwise the
size is chosen adaptively by CHEBOP2.

(D. Fortunato and A. Townsend, Fast Poisson solvers for spectral methods,
2017.)
"""
function chebfun2_poisson(f::ChebFun2, varargin...)
    nargin = 1 + length(varargin)
    # Solve for u on the same domain as f, adjust diffmat to include scaling:
    dom = f.domain
    scl_x = (2 / (dom[2] - dom[1]))^2
    scl_y = (2 / (dom[4] - dom[3]))^2

    # Not enough input arguments so we call chebop2 to adaptively select a
    # discretization size:
    if nargin == 1
        # Call is POISSON(F) so set G = 0 and use chebop2 to determine the
        # discretization size:
        g = 0
        N = chebop2_setupLaplace(f.domain)
        N.bc = g
        return mldivide(N, f)
    elseif nargin == 2
        # Call is POISSON(F, G) so use chebop2 to determine the discretization
        # size:
        g = varargin[1]
        if !(g isa ChebFun2)
            g = chebfun2(g, f.domain)
        end
        N = chebop2_setupLaplace(f.domain)
        # Note: chebfun2/subsref (e.g. g(-1,:)) does not work here, so we use
        #       feval instead. Is this a bug?
        N.lbc = feval(g, f.domain[1], :)
        N.rbc = feval(g, f.domain[2], :)
        N.dbc = feval(g, :, f.domain[3])
        N.ubc = feval(g, :, f.domain[4])
        return mldivide(N, f)
    end

    # We are given a discretization size. It's solve time!
    g = varargin[1]
    m = Int(varargin[2])
    method = ""
    if nargin == 3
        # Call must be POISSON(F, G, N) so employ an NxN discretization:
        n = m # square discretization
    elseif nargin == 4
        # The user typed one of the following:
        # POISSON(F, G, N, METHOD) or POISSON(F, G, M, N).
        if _sa_isstr(varargin[3])
            # Call is POISSON(F, G, N, METHOD):
            method = String(varargin[3])
            n = m # square discretization
        else
            # Call is POISSON(F, G, M, N):
            n = Int(varargin[3])
        end
    elseif nargin == 5
        # We are given a discretization size and a method. It's solve time!
        # Call must be POISSON(F, G, M, N, METHOD).
        n = Int(varargin[3])
        method = String(varargin[4])
    else
        cheb_error("CHEBFUN2:POISSON:NARGIN", "Too many input arguments to chebfun2.poisson().")
    end

    # Set the error tolerance for solve:
    tol = chebfun2eps()

    # Compute the Chebyshev coefficients of rhs:
    Cf, Df, Rf = coeffs2(f, m, n; nargout = 3)

    # Solver only deals with zero homogeneous Dirichlet conditions. Therefore,
    # if nonzero Dirichlet conditions are given, we solve lap(u) = f with
    # u|bc = g as u = v + w, where v|bc = g, and lap(w) = f - lap(v), w|bc = 0:
    if g isa Number || g isa ChebFun2 || g isa Function
        # Make double or function handle into chebfun2:
        if g isa Number || g isa Function
            g = chebfun2(g, f.domain)
        end
        if g.domain == f.domain
            # Adjust the rhs, if nonzero:
            lapg = lap(g)
            if !iszero(lapg)
                Cg, Dg, Rg = coeffs2(lapg, m, n; nargout = 3)
                Cf = hcat(Cf, Cg)
                Z = zeros(size(Df, 1), size(Dg, 1))
                Df = [Df Z; transpose(Z) -Dg]
                Rf = hcat(Rf, Rg)
            end
        else
            cheb_error("CHEBFUN2:POISSON:BC", "Dirichlet data should be on the same domain as F.")
        end
    else
        cheb_error("CHEBFUN2:POISSON", "Dirichlet data needs to be given as a scalar or function.")
    end

    # Convert rhs to C^{(3/2)} coefficients:
    Cf = _poisson_cheb2ultra(Cf)
    Rf = _poisson_cheb2ultra(Rf)

    # Construct M, the multiplication matrix for (1-x^2) in the C^(3/2) basis
    jj = collect(0.0:n-1)
    dsub = -1 ./ (2 .* (jj .+ 3 / 2)) .* (jj .+ 1) .* (jj .+ 2) .* 1 ./ 2 ./ (1 / 2 .+ jj .+ 2)
    dsup = -1 ./ (2 .* (jj .+ 3 / 2)) .* (jj .+ 1) .* (jj .+ 2) .* 1 ./ 2 ./ (1 / 2 .+ jj)
    d = -dsub .- dsup
    Mn = _poisson_spdiags3(dsub, d, dsup, n)
    # Construct D^{-1}, which undoes the scaling from the Laplacian identity
    invDn = spdiagm(0 => -1 ./ (jj .* (jj .+ 3) .+ 2))
    Tn = scl_y * invDn * Mn

    jj = collect(0.0:m-1)
    dsub = -1 ./ (2 .* (jj .+ 3 / 2)) .* (jj .+ 1) .* (jj .+ 2) .* 1 ./ 2 ./ (1 / 2 .+ jj .+ 2)
    dsup = -1 ./ (2 .* (jj .+ 3 / 2)) .* (jj .+ 1) .* (jj .+ 2) .* 1 ./ 2 ./ (1 / 2 .+ jj)
    d = -dsub .- dsup
    Mm = _poisson_spdiags3(dsub, d, dsup, m)
    invDm = spdiagm(0 => -1 ./ (jj .* (jj .+ 3) .+ 2))

    # Construct T = D^{-1} * M:
    Tm = scl_x * invDm * Mm
    Cf = invDm * Cf
    Rf = invDn * Rf

    local u
    lm = lowercase(method)
    if lm == "bartelsstewart"
        ##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        ##%%%%%  Bartels-Stewart method %%%%%%%
        ##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        # Solve TmX + XTn' = F using Bartels-Stewart, which requires O(n^3)
        # operations:
        X = chebop2_bartelsStewart(Matrix(Tm), eye(n), eye(m), Matrix(Tn), Cf * Df * transpose(Rf), 0, 0)
        # Convert back to Chebyshev
        X = permutedims(_poisson_ultra1mx2cheb(permutedims(_poisson_ultra1mx2cheb(X))))
        u = chebfun2(X, f.domain, "coeffs")
    elseif lm in ("adi", "fadi", "")
        ##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        ##%%%%%  Alternating Direction Implicit method %%%%%%%
        ##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        # Solve TmX + XTn' = F using ADI, which requires
        # O(n^2log(n)log(1/eps)) operations:

        # An ADI method will be used (either given by the user, or selected
        # by us.)

        # Compute ADI shifts
        a = -4 / pi^2 * scl_y
        b = -39 * mpower(float(n), -4.0) * scl_y
        c = 39 * mpower(float(m), -4.0) * scl_x
        dd = 4 / pi^2 * scl_x
        p, q = chebop2_adiShifts(a, b, c, dd, tol)

        if isempty(lm)
            # Let's go and pick a good method to use:
            # Test if we should use ADI or FADI:
            rho = size(Cf, 2) # Rank of rhs
            adi_test = (min(m, n) < rho * length(p) / 2) # Worth doing FADI?
            lm = adi_test ? "adi" : "fadi"
        end

        # Solve matrix equation:
        if lm == "adi"
            # Run the ADI method:
            X = chebop2_adi(Tm, -transpose(Tn), Cf * Df * transpose(Rf), p, q)
            # Convert back to Chebyshev
            X = permutedims(_poisson_ultra1mx2cheb(permutedims(_poisson_ultra1mx2cheb(X))))
            u = chebfun2(X, f.domain, "coeffs")
        else
            # Run the FADI method:
            UX, DX, VX = chebop2_fadi(Tm, -Tn, Cf * Df, Rf, p, q)
            # Convert back to Chebyshev:
            UX = _poisson_ultra1mx2cheb(UX)
            VX = _poisson_ultra1mx2cheb(VX)
            UX = chebfun(UX, dom[3:4], "coeffs")
            VX = chebfun(VX, dom[1:2], "coeffs")
            u = ChebFun2()
            u.cols = UX
            u.rows = VX
            u.pivotValues = 1 ./ diag(DX)
            u.domain = dom
        end
    else
        cheb_error("CHEBFUN2:POISSON:SOLVER", "Method supplied to chebfun2.poisson() is not recognized.")
    end

    # Add back in the boundary data:
    return plus(u, g)
end

# MATLAB spdiags([dsub d dsup], [-2 0 2], n, n): column j of the input
# matrix holds diagonal k at rows (j - k) for k < 0 and (j) for k >= 0 (i.e.
# B(i, k) is the entry in column i of the matrix... see MATLAB spdiags).
function _poisson_spdiags3(dsub, d, dsup, n)
    # spdiags(B, d, m, n): for d >= 0, A(i, i+d) = B(i+d, k); for d < 0,
    # A(i-d, i) = B(i, k)  (square case m == n).
    I = Int[]
    J = Int[]
    V = Float64[]
    for i in 1:n
        # diagonal 0
        push!(I, i); push!(J, i); push!(V, d[i])
        # diagonal -2: A(i+2, i) = B(i, 1)
        if i + 2 <= n
            push!(I, i + 2); push!(J, i); push!(V, dsub[i])
        end
        # diagonal +2: A(i, i+2) = B(i+2, 3)
        if i + 2 <= n
            push!(I, i); push!(J, i + 2); push!(V, dsup[i+2])
        end
    end
    return sparse(I, J, V, n, n)
end

# CHEB2ULTRA   Convert vector of Chebyshev coefficients to C^(3/2).
# (Applies the conversion to each column of X if X is a matrix.)
function _poisson_cheb2ultra(X)
    # First convert the matrix of Chebyshev coefficients to a matrix of
    # Legendre coefficients:
    m = size(X, 1)
    if m <= 10000 # Determined experimentally
        S = _poisson_cheb2leg_mat(m)
        X = S * X
    else
        X = cheb2leg(X)
    end
    # Now, convert the matrix of Legendre coefficients to a matrix of
    # ultraspherical coefficients:
    S = _poisson_leg2ultra_mat(m)
    return S * X
end

# ULTRA1MX2CHEB    Convert vector of (1-x^2)C^(3/2) coefficients to Chebyshev.
function _poisson_ultra1mx2cheb(X)
    # First, convert the matrix of (1-x^2)C^(3/2)(x) coefficients to Legendre
    # coefficients:
    m = size(X, 1)
    S = _poisson_ultra1mx2leg_mat(m)
    X = S * X
    # Now, convert the matrix of Legendre coefficient to a matrix of Chebyshev
    # coefficients:
    if m <= 10000 # Determined experimentally
        S = _poisson_leg2cheb_mat(m)
        return S * X
    else
        return leg2cheb(X)
    end
end

# LEG2ULTRA_MAT Conversion matrix from Legendre coefficients to C^(3/2).
function _poisson_leg2ultra_mat(n)
    lam = 1 / 2
    dg = lam ./ (lam .+ collect(2.0:n-1))
    v = vcat(1.0, lam / (lam + 1), dg)
    w = vcat(0.0, 0.0, -dg)
    # spdiags([v w], [0 2], n, n): A(i, i) = v(i), A(i, i+2) = w(i+2).
    I = Int[]
    J = Int[]
    V = Float64[]
    for i in 1:n
        push!(I, i); push!(J, i); push!(V, v[i])
        if i + 2 <= n
            push!(I, i); push!(J, i + 2); push!(V, w[i+2])
        end
    end
    return sparse(I, J, V, n, n)
end

# ULTRA1MX2LEG_MAT Conversion matrix for (1-x^2)C^(3/2) to Legendre.
function _poisson_ultra1mx2leg_mat(n)
    d = ones(n)
    S = spdiagm(0 => collect((1:n) .* (2:(n+1)) ./ 2 ./ collect(3/2:1:n+1/2)))
    # spdiags([d, -d], [0, -2], n, n): A(i, i) = d(i), A(i+2, i) = -d(i).
    I = Int[]
    J = Int[]
    V = Float64[]
    for i in 1:n
        push!(I, i); push!(J, i); push!(V, d[i])
        if i + 2 <= n
            push!(I, i + 2); push!(J, i); push!(V, -d[i])
        end
    end
    return sparse(I, J, V, n, n) * S
end

# CHEB2LEG_MAT Construct the cheb2leg conversion matrix.
function _poisson_cheb2leg_mat(N)
    # This for-loop is a faster and more accurate way of doing:
    # Lambda = @(z) exp(gammaln(z+1/2) - gammaln(z+1));
    # vals = Lambda( (0:2*N-1)'/2 );
    vals = zeros(2 * N)
    vals[1] = sqrt(pi)
    vals[2] = 2 / vals[1]
    for i in 2:2:2*(N-1)
        vals[i+1] = vals[i-1] * (1 - 1 / i)
        vals[i+2] = vals[i] * (1 - 1 / (i + 1))
    end
    L = zeros(N, N)
    for j in 0:N-1
        for k in j+2:2:N-1
            L[j+1, k+1] = -k * (j + 0.5) * (vals[(k-j-2)+1] / (k - j)) * (vals[(k+j-1)+1] / (j + k + 1))
        end
    end
    c = sqrt(pi) / 2
    for j in 1:N-1
        L[j+1, j+1] = c / vals[2*j+1]
    end
    L[1, 1] = 1
    return L
end

# LEG2CHEB_MAT Construct the leg2cheb conversion matrix.
function _poisson_leg2cheb_mat(N)
    vals = zeros(2 * N)
    vals[1] = sqrt(pi)
    vals[2] = 2 / vals[1]
    for i in 2:2:2*(N-1)
        vals[i+1] = vals[i-1] * (1 - 1 / i)
        vals[i+2] = vals[i] * (1 - 1 / (i + 1))
    end
    M = zeros(N, N)
    for j in 0:N-1
        for k in j:2:N-1
            M[j+1, k+1] = 2 / pi * vals[(k-j)+1] * vals[(k+j)+1]
        end
    end
    M[1, :] = 0.5 .* M[1, :]
    return M
end

# ---------------------------------------------------------------- randnfun2 --
"""
    f = randnfun2(lambda = 1)
    f = randnfun2(lambda, dom)
    f = randnfun2(lambda, "big")       (also "norm")
    f = randnfun2(lambda, "trig")

Smooth random function in 2D (port of randnfun2.m): a CHEBFUN2 on
[-1,1,-1,1] (or DOM = [A,B,C,D]) with maximum frequency about 2pi/LAMBDA in
both directions and standard normal distribution N(0,1) at each point.  It
is obtained by calling RANDNFUN2(T, 'trig') on a domain of dimensions about
20% greater and restricting the result.  With "trig" the result is a random
doubly periodic function (a finite bivariate Fourier series with
independent normally distributed coefficients of equal variance); with
"big" it is divided by sqrt(LAMBDA).  Arguments may be given in any order.
"""
function randnfun2(varargin...)
    lambda, dom, makebig, trig = _randnfun2_parseInputs(varargin...)

    local f
    if trig    # periodic case: random bivariate Fourier series
        m = mround(Int, (dom[2] - dom[1]) / lambda)
        m2 = 2 * m + 1
        n = mround(Int, (dom[4] - dom[3]) / lambda)
        n2 = 2 * n + 1
        c = randn(n2, m2) .+ im .* randn(n2, m2)   # random coefficients on a square
        x, y = _sa_meshgrid(-m:m, -n:n)
        if m > 0 && n > 0
            c = c .* (((x ./ m) .^ 2 .+ (y ./ n) .^ 2) .<= 1)  # confine to a disk for isotropy
        end
        c = c ./ sqrt(count(!iszero, c))           # ensure var = 1 at each point
        f = chebfun2(c, dom, "coeffs", "trig")
        f = real(f)
        if makebig
            f = mrdivide(f, sqrt(lambda))          # normalize for 2D white noise
        end
    else       # nonperiodic case: call periodic case and restrict
        if lambda == Inf
            f = chebfun2(randn(), dom)    # random constant function
            if makebig
                f = mrdivide(f, sqrt(lambda))      # zero function
            end
            return f
        end
        m = mround(Int, 1.2 * (dom[2] - dom[1]) / lambda + 2)
        n = mround(Int, 1.2 * (dom[4] - dom[3]) / lambda + 2)
        dom2 = [dom[1], dom[1] + m * lambda, dom[3], dom[3] + n * lambda]
        if makebig
            f = randnfun2(lambda, dom2, "big", "trig")
        else
            f = randnfun2(lambda, dom2, "trig")
        end
        # restrict the result to the prescribed domain
        f = restrict(f, dom)
    end
    return f
end

function _randnfun2_parseInputs(varargin...)
    lambda = NaN
    dom = nothing
    makebig = false
    trig = false
    for v in varargin
        if v isa AbstractString || v isa Symbol
            s = String(v)
            if s[1] == 'n' || s[1] == 'b'
                makebig = true
            elseif s[1] == 't'
                trig = true
            else
                cheb_error("CHEBFUN:randnfun2", "Unrecognized string input")
            end
        elseif !(v isa Number) && length(v) != 1
            dom = Float64.(vec(collect(v)))
        else
            lambda = Float64(v isa Number ? v : v[1])
        end
    end
    if isnan(lambda)
        lambda = 1.0             # default space scale
    end
    if dom === nothing
        dom = [-1.0, 1.0, -1.0, 1.0]    # default domain
    end
    return lambda, dom, makebig, trig
end
