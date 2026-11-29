# Port of pswf.m and pswfpts.m (prolate spheroidal wave functions and
# associated quadrature rules).

"""
    P = pswf(N, c)
    P = pswf(N, c, dom)
    V = pswf(N, c, "coeffs")              (normalised Legendre coefficients)
    V = pswf(N, c, dom, "coeffs")
    P, lam = pswf(N, c, ...; nargout=2)

Port of pswf.m: the `N`th prolate spheroidal wave function(s) with bandwidth
`c` on [-1, 1] (`N` may be a vector of non-negative integers).  With output
type "coeffs" the matrix of (normalised) Legendre coefficients is returned
(one column per entry of `N`); otherwise (the default "chebfun") a ChebFun
is built from `leg2cheb` of these coefficients.  `lam` are the eigenvalues.
"""
function pswf(N, c::Real, dom = nothing, output_type = nothing; nargout::Int = 1)
    # Parse inputs:
    if dom === nothing
        dom = [-1.0, 1.0]
        output_type = "chebfun"
    elseif output_type === nothing
        if dom isa AbstractString || dom isa Symbol
            output_type = String(dom)
            dom = [-1.0, 1.0]
        else
            output_type = "chebfun"
        end
    end
    Nv = N isa Number ? [N] : vec(collect(N))
    if !(all(x -> mround(x) == x, Nv) && all(>=(0), Nv))
        cheb_error("Input N must be vector of non-negative integers.")
    end
    if !(c > 0)
        cheb_error("Input C must be a positive scalar.")
    end
    domv = floatvec(dom)
    if !(length(domv) == 2 && all(isfinite, domv))
        cheb_error("Domain must be a finite two-vector.")
    end
    Nv = Int.(Nv)

    # Initial discretisation size:
    M = Int(maximum(ceil.([2 * sqrt(c) .* Nv; 2 * c; 20])))

    # Loop until happy:
    ishappy = [false]
    tol = eps()
    count = 0
    local V, lam
    # (MATLAB `while ~ishappy` on a vector loops while ALL columns are unhappy.)
    while mtrue(.!ishappy)
        # Construct the matrix (Legendre coefficients, see [1]):
        j = collect(0.0:M)
        Adia = j .* (j .+ 1) .+ c^2 .* (2 .* j .* (j .+ 1) .- 1) ./ ((2 .* j .+ 3) .* (2 .* j .- 1))
        Asup = c^2 .* (j .+ 2) .* (j .+ 1) ./ ((2 .* j .+ 3) .* sqrt.((2 .* j .+ 5) .* (2 .* j .+ 1)))
        # Asub(3:end) (entries for j >= 2, which are real):
        jj = j[3:end]
        Asub = c^2 .* jj .* (jj .- 1) ./ ((2 .* jj .- 1) .* sqrt.((2 .* jj .- 3) .* (2 .* jj .+ 1)))
        A = diagm(-2 => Asub, 0 => Adia, 2 => Asup[1:end-2])

        # Split into even and odd parts:
        Ae = A[1:2:end, 1:2:end]
        Ao = A[2:2:end, 2:2:end]
        # Compute eigenvectors:
        De, Ve = eigen(Symmetric(Ae))
        idx = msortperm(De)
        lame = De[idx]
        Ve = Ve[:, idx]
        Do, Vo = eigen(Symmetric(Ao))
        idx = msortperm(Do)
        lamo = Do[idx]
        Vo = Vo[:, idx]
        # Reassemble full V:
        V = zeros(M + 1, M + 1)
        V[1:2:end, 1:2:end] = Ve
        V[2:2:end, 2:2:end] = Vo
        lam = zeros(M + 1)
        lam[1:2:end] = lame
        lam[2:2:end] = lamo

        # Check discretisation size was large enough:
        ishappy = vec(sum(abs.(V[end-3:end, Nv.+1]); dims = 1)) ./ (2 * length(Nv)) .< tol
        if mtrue(.!ishappy)
            M = 2 * M
        end
        count = count + 1
        if count > 10
            break
        end
    end

    # Extract required columns and normalise:
    V = V[:, Nv.+1] .* sqrt.(collect(0:M) .+ 1 / 2)
    lam = lam[Nv.+1]

    # Trim negligible coefficients:
    Mx = vec(mmaxdim(abs.(V), 2))
    idx = findlast(>(eps()), Mx)
    V = V[1:idx, :]
    V = transpose(1 ./ sqrt.(Nv .+ 0.5)) .* V

    # Enforce sign conventions (see [3], eq. (30.4.1)):
    m = collect(0:fld(idx - 1, 2))
    iseven_ = mod.(Nv, 2) .== 0
    if any(iseven_)
        L0 = (-1.0) .^ m ./ (beta.(m, 0.5) .* m)
        L0[1] = 1
        V0 = vec(transpose(L0) * V[1:2:end, iseven_])
        currentSign = sign.(V0)
        desiredSign = 1 .- mod.(Nv[iseven_], 4)
        scl = currentSign .* desiredSign
        V[:, iseven_] = transpose(scl) .* V[:, iseven_]
    end
    if !all(iseven_)
        Lp0 = 2 .* (-1.0) .^ m ./ beta.(m .+ 1, 0.5)
        Lp0 = Lp0[1:length(V[2:2:end, 1])]
        Vp0 = vec(transpose(Lp0) * V[2:2:end, .!iseven_])
        currentSign = sign.(Vp0)
        desiredSign = 1 .- mod.(Nv[.!iseven_] .- 1, 4)
        scl = currentSign .* desiredSign
        V[:, .!iseven_] = transpose(scl) .* V[:, .!iseven_]
    end

    if lowercase(String(output_type)) == "coeffs"
        P = V
    else
        # Convert to Chebyshev coefficients and construct a CHEBFUN:
        W = leg2cheb(V)
        W = W isa AbstractVector ? reshape(W, :, 1) : copy(W)
        isodd_ = .!iseven_
        W[1:2:end, isodd_] .= 0
        W[2:2:end, .!isodd_] .= 0
        P = chebfun(W, domv, "coeffs")
    end
    return nargout <= 1 ? P : (P, lam)
end

"""
    x = pswfpts(N, c)
    x = pswfpts(N, c, dom)
    x = pswfpts(N, c, quadtype)          (quadtype = "roots" (default) or "ggq")
    x = pswfpts(N, c, dom, quadtype)
    x, w = pswfpts(N, c, ...; nargout=2)

Port of pswfpts.m: the `N` roots `x` (column Vector) of the `N`th PSWF with
bandwidth `c` and the weights `w` (a MATLAB row vector, returned as a Vector)
of the interpolatory PSWF quadrature rule; with "ggq" the `N`-point
generalised Gauss quadrature rule (exact for PSWFs of order up to 2N-1).
"""
function pswfpts(N::Real, c::Real, dom = nothing, quadtype = nothing; nargout::Int = 1)
    nargin = 2 + (dom !== nothing) + (quadtype !== nothing)
    if nargin < 3
        dom = [-1.0, 1.0]
        quadtype = "roots"
    end
    if nargin == 3
        if dom isa AbstractString || dom isa Symbol
            quadtype = String(dom)
            dom = [-1.0, 1.0]
        else
            quadtype = "roots"
        end
    end
    if !(mround(N) == N && N >= 0)
        cheb_error("Input N must be a non-negative integer.")
    end
    if !(c > 0)
        cheb_error("Input C must be a non-negative scalar.")
    end
    domv = floatvec(dom)
    if !(length(domv) == 2 && all(isfinite, domv))
        cheb_error("Domain must be a finite two-vector.")
    end
    N = Int(N)

    if N == 0
        return nargout <= 1 ? Float64[] : (Float64[], Float64[])
    end

    if lowercase(String(quadtype)) == "ggq"
        x, w = _pswf_ggq(N, c)
    else
        x, w = _pswf_rootsquad(N, c)
    end

    # Enforce symmetry:
    x = (x .+ (-reverse(x))) ./ 2
    w = (w .+ reverse(w)) ./ 2

    # Scale:
    if nargin >= 3
        x = _pswf_scaleNodes(x, domv)
        w = _pswf_scaleWeights(w, domv)
    end
    return nargout <= 1 ? x : (x, w)
end

function _pswf_rootsquad(N, c)
    # Nodes are roots of Nth PSWF.
    V = pswf(0:N, c, [-1.0, 1.0], "coeffs")
    x = _pswf_legroots(V[:, end])
    # Weights computed via the Vandermonde-like (with PSWFs) system:
    S = 2 .* V[1, 1:N]
    P = _pswf_legpolyval(V[:, 1:N], x)
    w = _pswf_mrdivide(S, P)
    return x, w
end

function _pswf_ggq(N, c, x = nothing)
    # Compute the N-point generalised Gauss quadrature rule for the PSWFs of
    # bandwidth c (see [3]).
    if x === nothing
        x = legpts(N)                       # Gauss-Legendre nodes
        a = 0.5
        x = asin.(a .* x) ./ asin(a)        # Hello, my old friend!
        if c > N
            # Use a continuation in c (initial guess for larger c):
            local w
            for cc in [collect(N:2:c); c]
                x, w = _pswf_ggq(N, cc, x)
            end
            return x, w
        end
    end

    V = pswf(0:2*N-1, c, [-1.0, 1.0], "coeffs")
    S = 2 .* V[1, :]    # Integral of each column (using orthogonality of Legendre)
    M = size(V, 1)
    C = _pswf_convertmat(M - 1, 0.5, 0.5)
    Vp = UpperTriangular(C) \ V[2:end, :]   # (C is upper triangular.)
    A = zeros(2 * N, 2 * N)
    dx = [Inf]
    for k in 1:10  # Quadratic convergence expected, so 10 iterations should be OK.
        A[1:2:end, :] = _pswf_legpolyval(V, x)
        A[2:2:end, :] = _pswf_legpolyval(Vp, x)
        w = _pswf_mrdivide(S, A)
        dx = w[2:2:end] ./ w[1:2:end]
        x = x .+ dx
        if norm(dx, Inf) < 1e-12
            break      # Escape clause
        end
    end
    if any(isnan, x) || any(abs.(x) .> 1)
        cheb_error("CHEBFUN:pswfpts:iterationfailure", "Newton iteration failed to converge.")
    elseif norm(dx, Inf) > 1e-10
        cheb_warn("CHEBFUN:pswfpts:possibleiterationfailure",
                  "Newton iteration may have failed to converge.")
    end
    w = _pswf_mrdivide(S, _pswf_legpolyval(V, x))
    return x, w
end

# MATLAB row-vector mrdivide S/P (solves w*P = S): w = (P.' \ S.').'.
_pswf_mrdivide(S::AbstractVector, P::AbstractMatrix) = vec(transpose(P) \ S)

function _pswf_legroots(v)
    # Roots of a Legendre series via the Legendre colleague matrix (see [1]).
    v = v[1:findlast(!=(0), v)]
    n = length(v) - 1
    Nr = 0:n
    a = (Nr .+ 1) ./ (2 .* Nr .+ 1)
    g = Nr ./ (2 .* Nr .+ 1)
    C = diagm(1 => a[1:n-1], -1 => g[2:n])
    C[end, :] = -v[1:n]
    D = -v[n-1] + (1 - 1 / n) * v[n+1]
    C[end, end-1] = D
    B = eye(n)
    B[n, n] = (2 - 1 / n) * v[n+1]
    x = eigvals(C, B)
    x = x[.!(abs.(imag.(x)) .> 1e-13)]
    x = x[.!(abs.(x) .> 1)]
    return msort(x)
end

function _pswf_legpolyval(c, x)
    # Evaluate a Legendre series (one column per series) at x (Clenshaw).
    c = c isa AbstractVector ? reshape(c, :, 1) : c
    X = repeat(vec(x), 1, size(c, 2))
    bk1 = zeros(size(X, 1), size(c, 2))
    bk2 = copy(bk1)
    e = ones(size(X, 1))
    n = size(c, 1) - 1
    for k in n:-1:1
        bk = e * transpose(c[k+1, :]) .+ (2 * k + 1) / (k + 1) .* X .* bk1 .- (k + 1) / (k + 2) .* bk2
        bk2 = bk1
        bk1 = bk
    end
    return e * transpose(c[1, :]) .+ X .* bk1 .- 0.5 .* bk2
end

function _pswf_scaleNodes(x, dom)
    if dom[1] == -1 && dom[2] == 1
        return x
    end
    return dom[2] .* (x .+ 1) ./ 2 .+ dom[1] .* (1 .- x) ./ 2
end

function _pswf_scaleWeights(w, dom)
    if dom[1] == -1 && dom[2] == 1
        return w
    end
    return ((dom[2] - dom[1]) / 2) .* w
end

# Port of ultraS.convertmat(n, K1, K2) / ultraS.spconvert (dense): conversion
# from the C^(K1) to the C^(K2+1) ultraspherical basis.
function _pswf_convertmat(n, K1, K2)
    S = eye(n)
    for s in K1:K2
        S = _pswf_spconvert(n, s) * S
    end
    return S
end

function _pswf_spconvert(n, lam)
    T = zeros(n, n)
    if lam == 0
        for i in 1:n
            T[i, i] = i == 1 ? 1.0 : 0.5
        end
        for i in 1:n-2
            T[i, i+2] = -0.5
        end
    else
        for i in 1:n
            T[i, i] = i == 1 ? 1.0 : (i == 2 ? lam / (lam + 1) : lam / (lam + (i - 1)))
        end
        for i in 1:n-2
            T[i, i+2] = -lam / (lam + (i + 1))
        end
    end
    return T
end
