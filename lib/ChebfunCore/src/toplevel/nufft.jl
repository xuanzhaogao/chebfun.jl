# Port of @chebfun/nufft.m, @chebfun/inufft.m, @chebfun/nufft2.m (Ruiz-Antolin
# & Townsend's low-rank nonuniform FFTs) and of MATLAB's pcg (used by inufft).

"""
    f = chebfun_nufft(c)                 (= fft(c))
    f = chebfun_nufft(c, x)              (type 2: f_j = sum_k c_k exp(-2 pi i x_j k))
    f = chebfun_nufft(c, x, 1)           (type 1: x = omega, frequencies)
    f = chebfun_nufft(c, x, 2)
    f = chebfun_nufft(c, x, tol)         (0 < tol < 1: type 1 with tolerance)
    f = chebfun_nufft(c, x, omega)       (type 3, length(omega) == size(c, 1))
    f = chebfun_nufft(c, x, omega, 3)
    f, p = chebfun_nufft(...; nargout=2) (p: a plan, p(c) applies the transform)

Port of @chebfun/nufft.m.
"""
function chebfun_nufft(c, x = nothing, omega = nothing, type = nothing; nargout::Int = 1)
    cv = c isa Number ? [c] : c
    if x === nothing
        p = coeffs -> _mfftdef(coeffs)
        f = p(cv)
    elseif omega === nothing
        f, p = _nufft_type2(cv, x, eps())
    elseif type === nothing
        type = omega
        if length(type) == 1
            type = type isa AbstractArray ? first(type) : type
            if type == 1
                f, p = _nufft_type1(cv, x, eps())
            elseif type == 2
                f, p = _nufft_type2(cv, x, eps())
            elseif type < 1 && type > 0 && length(cv) > 1
                tol = type
                f, p = _nufft_type1(cv, x, tol)
            elseif length(cv) == 1
                f, p = _nufft_type3(cv, x, [type], eps())
            else
                cheb_error("CHEBFUN:CHEBFUN:nufft:type", "Unrecognised NUFFT type.")
            end
        elseif length(type) == size(cv, 1)
            f, p = _nufft_type3(cv, x, omega, eps())
        else
            cheb_error("CHEBFUN:CHEBFUN:nufft:syntax",
                       "Unrecognised number of arguments to NUFFT.")
        end
    elseif type == 3
        f, p = _nufft_type3(cv, x, omega, eps())
    else
        cheb_error("CHEBFUN:CHEBFUN:nufft:syntax", "Unrecognised number of arguments to NUFFT.")
    end
    return nargout <= 1 ? f : (f, p)
end

# MATLAB fft(X) along the first non-singleton dimension.
_mfftdef(A::AbstractVector) = mfft(A)
_mfftdef(A::AbstractMatrix) = mfft(A)
_mifftdef(A::AbstractVector) = mifft(A)
_mifftdef(A::AbstractMatrix) = mifft(A)

function _nufft_type1(c, omega, tol)
    # Type-I NUFFT: f_j = sum_k c_k exp(-2 pi i j omega_k / N), j = 0..N-1.
    N = size(omega, 1)
    _, t, _, K = _nufft_algorithmicParameters(omega ./ N, size(c, 1), tol; nout = 4)
    u, v = _nufft_constructAK(omega ./ N, collect(0.0:N-1), K)
    function p(c)
        nc = length(c)
        cK = repeat(vec(c), 1, K)
        tmp1 = conj.(cK .* u)
        # tmp1 = full(I(:,t)*tmp1) with I = speye(numel(c)):
        acc = zeros(ComplexF64, nc, K)
        for j in eachindex(t)
            @views acc[t[j], :] .+= tmp1[j, :]
        end
        tmp2 = conj.(mifft(acc, nothing, 1))
        return N .* vec(sum(v .* tmp2; dims = 2))
    end
    f = p(c)
    return f, p
end

function _nufft_type2(c, x, tol)
    # Type-II NUFFT: f_j = sum_k c_k exp(-2 pi i x_j k), k = 0..N-1.
    _, t, _, K = _nufft_algorithmicParameters(x, size(c, 1), tol; nout = 4)
    u, v = _nufft_constructAK(x, collect(0.0:size(c, 1)-1), K)
    function p(c)
        cK = repeat(vec(c), 1, K)
        tmp = mfft(cK .* v, nothing, 1)
        tmp = tmp[t, :]
        return vec(sum(u .* tmp; dims = 2))
    end
    f = p(c)
    return f, p
end

function _nufft_type3(c, x, omega, tol)
    c, x, omega = _fft_pack_axes(c), _fft_pack_axes(x), _fft_pack_axes(omega)
    native = _nufft_native_type3(c, x, omega, tol)
    native === nothing || return native, nothing
    # Type-III NUFFT: f_j = sum_k c_k exp(-2 pi i x_j omega_k).
    x = x isa Number ? [x] : x
    omega = omega isa Number ? [omega] : vec(omega)
    N = size(x, 1)
    s, t, _, K = _nufft_algorithmicParameters(x, size(c, 1), tol; nout = 4)
    t_vec = t .- 1
    u, v = _nufft_constructAK(x, omega, K)
    On = ones(N)
    D1 = repeat((On .- (s .- t_vec) ./ N), 1, K)
    D2 = repeat((s .- t_vec) ./ N, 1, K)
    D3 = repeat(exp.(-2 * pi * im .* omega), 1, K)
    u = [D1 .* u D2 .* u]
    v = [v D3 .* v]
    c = vec(c)
    f, p1 = _nufft_type1(v[:, 1] .* c, omega, eps())
    f = u[:, 1] .* f[t]
    for s in 2:size(u, 2)
        tmp1 = p1(v[:, s] .* c)
        f = f .+ u[:, s] .* tmp1[t]
    end
    return f, nothing
end

# FastTransforms' prepared type III batches the inner type I transforms.
# Keep its mutable scratch local and prepare its double-precision FFTs
# under the same one-thread policy as the other FFT plans.
_nufft_native_type3(c, x, omega, tol) = nothing

function _nufft_native_type3(c::AbstractVector{<:Union{Float64,ComplexF64}},
                             x::AbstractVector{Float64}, omega::AbstractVector{Float64},
                             tol::Float64)
    isassigned(_basis_backend) || return nothing
    n = length(c)
    1024 <= n <= 8192 && length(x) == length(omega) == n || return nothing
    _fft_matlab_batching() && return nothing
    all(isfinite, c) || return nothing
    # The measured layouts have one point and frequency per uniform grid
    # cell, with bounded jitter. Frequencies must also stay in the
    # low-rank approximation's interval [0, n].
    for (k, (point, freq)) in enumerate(zip(x, omega))
        0 <= point <= 1 && abs(n*point - (k-1)) <= 0.125 || return nothing
        0 <= freq <= n && abs(freq - (k-1)) <= 0.25 || return nothing
    end
    # At exact grids the port and dependency have separate degenerate
    # low-rank formulas. Keep the port's existing behavior there.
    any(t -> !isinteger(n*t), x) && any(t -> !isinteger(t), omega) || return nothing
    makeplan = () -> _basis_backend[].plan_nufft3(x, omega, tol)
    plan = lock(FFTW.fftwlock) do
        # FastTransforms does not expose FFTW's per-plan keyword.
        _fft_preserve_single_threads() do
            _fft_has_thread_query(Float64) || return makeplan()
            _fft_with_planner_threads(makeplan, Float64, _fft_planner_threads(Float64), 1)
        end
    end
    return _nufft_apply_type3(plan, c)
end

function _nufft_apply_type3(plan, c)
    f = Vector{ComplexF64}(undef, length(c))
    return mul!(f, plan, Vector{ComplexF64}(c))
end

function _nufft_algorithmicParameters(x, N, tol = nothing; nout = 3)
    # Algorithmic parameters from [1]:
    s = mround.(N .* x)
    t = Int.(mod.(s, N)) .+ 1
    gam = norm(vec(N .* x .- s), Inf)
    if nout > 3
        # Choose K to satisfy the error bound in [1]:
        xi = log(log(10 / tol) / gam / 7)
        lw = xi - log(xi) + log(xi) / xi + 0.5 * log(xi)^2 / xi^2 - log(xi) / xi^2
        K = ceil(Int, 5 * gam * exp(lw))
        return s, t, gam, K
    end
    return s, t, gam
end

function _nufft_constructAK(x, omega, K)
    # Construct a low rank approximation to A = exp(-2 pi i x omega).
    N = size(omega, 1)
    s, _, gam = _nufft_algorithmicParameters(x, N)
    er = N .* x .- s
    scl = exp.(-im * pi .* er)
    u = repeat(scl, 1, K) .* (_ndct_ChebP(K - 1, er ./ gam) * _nufft_besselCoeffs(K, gam))
    v = _ndct_ChebP(K - 1, 2 .* omega ./ N .- 1)
    return u, v
end

function _nufft_besselCoeffs(K, gam)
    # The bivariate Chebyshev coefficients for the function f(x,y) =
    # exp(-i*x.*y) on the domain [-gam, gam]x[0,2*pi] are given by Lemma A.2
    # of Townsend's DPhil thesis.
    arg = -gam * pi / 2
    cfs = zeros(ComplexF64, K, K)
    for j in 1:K, i in 1:K
        pp = j - 1      # [pp, qq] = meshgrid(0:K-1)
        qq = i - 1
        # Only the entries with pp + qq even are nonzero (the others are
        # set to zero in MATLAB after evaluation).
        if iseven(pp + qq)
            cfs[i, j] = 4 * im^qq * besselj((pp + qq) / 2, arg) * besselj((qq - pp) / 2, arg)
        end
    end
    cfs[1, :] = cfs[1, :] ./ 2
    cfs[:, 1] = cfs[:, 1] ./ 2
    return cfs
end

# ------------------------------------------------------------------ INUFFT --

"""
    c = chebfun_inufft(f)                  (= ifft(f))
    c = chebfun_inufft(f, x)               (inverse of type-2 NUFFT)
    c = chebfun_inufft(f, x, type)         (type = 1 or 2)
    c = chebfun_inufft(f, x, type, tol)
    c, p = chebfun_inufft(...; nargout=2)

Port of @chebfun/inufft.m (conjugate gradients on the Toeplitz normal
equations, using a port of MATLAB's `pcg`).
"""
function chebfun_inufft(f, x = nothing, type = nothing, tol = nothing; nargout::Int = 1)
    if x === nothing
        p = fvals -> _mifftdef(fvals)
        c = p(f)
    elseif type === nothing
        c, p = _inufft_type2(f, x, eps())
    elseif tol === nothing
        if length(type) == 1
            if type == 1
                c, p = _inufft_type1(f, x, eps())
            elseif type == 2
                c, p = _inufft_type2(f, x, eps())
            else
                cheb_error("CHEBFUN:CHEBFUN:inufft:type", "Unrecognised NUFFT type.")
            end
        elseif length(type) == size(f, 1)
            cheb_error("CHEBFUN:CHEBFUN:inufft:three", "Type 3 NUIFFT has not been implemented")
        else
            cheb_error("CHEBFUN:CHEBFUN:inufft:syntax", "Unrecognised input arguments to INUFFT.")
        end
    else
        if length(type) == 1 && length(tol) == 1
            if type == 1
                c, p = _inufft_type1(f, x, tol)
            elseif type == 2
                c, p = _inufft_type2(f, x, tol)
            else
                cheb_error("CHEBFUN:CHEBFUN:inufft:type", "Unrecognised INUFFT type.")
            end
        elseif length(type) == size(f, 1)
            cheb_error("CHEBFUN:CHEBFUN:inufft:three", "Type 3 NUIFFT has not been implemented")
        elseif length(tol) > 1
            cheb_error("CHEBFUN:CHEBFUN:inufft:tol", "Tolerance parameter to INUFFT must be a scalar.")
        else
            cheb_error("CHEBFUN:CHEBFUN:inufft:syntax", "Unrecognised input arguments to INUFFT.")
        end
    end
    return nargout <= 1 ? c : (c, p)
end

function _inufft_type1(f, omega, tol)
    N = size(omega, 1)
    col = chebfun_nufft(ones(N), omega, 1)
    row = conj.(col)
    row[1] = col[1]
    _, pt0 = chebfun_nufft(f, omega ./ N, 2; nargout = 2)
    pt = g -> conj.(pt0(conj.(g)))
    Afun = g -> _inufft_fastToeplitz(col, row, g)
    function plan1(f)
        c, flag, relres = _mpcg(Afun, vec(f), 100 * tol, 50)
        c = pt(c)
        if flag != 0
            cheb_warn("CHEBFUN:CHEBFUN:inufft1:tolerance",
                      @sprintf("Conjugate gradient method failed to converge to a tolerance of %1.2e in %d iterations.  Tolerance reached was %1.2e.",
                               100 * tol, 50, relres))
        end
        return c
    end
    c = plan1(f)
    return c, plan1
end

function _inufft_type2(f, x, tol)
    N = size(x, 1)
    row, pct0 = chebfun_nufft(ones(N), N .* x, 1; nargout = 2)
    col = conj.(row)
    row[1] = col[1]
    pct = g -> conj.(pct0(conj.(g)))
    AFun = g -> _inufft_fastToeplitz(col, row, g)
    function plan2(f)
        c, flag, relres = _mpcg(AFun, pct(vec(f)), 100 * tol, 50)
        if flag != 0
            cheb_warn("CHEBFUN:CHEBFUN:inufft2:tolerance",
                      @sprintf("Conjugate gradient method failed to converge to a tolerance of %1.2e in %d iterations.  Tolerance reached was %1.2e.",
                               100 * tol, 50, relres))
        end
        return c
    end
    c = plan2(f)
    return c, plan2
end

function _inufft_fastToeplitz(col, row, x)
    # Fast Toeplitz matrix-vector product via circulant embedding.
    m = size(x, 1)
    b = _inufft_fastCirculant([col; 0; row[end:-1:2]], [x; zeros(m)])
    return b[1:m]
end

function _inufft_fastCirculant(col, x)
    d = mfft(col)                            # eigenvalues of A
    return mifft(d .* mfft(x))               # FFT diagonalizes A
end

"""
    x, flag, relres, iter = _mpcg(Afun, b, tol=1e-6, maxit=min(n,20))

Port of MATLAB's `pcg` (no preconditioner, zero initial guess) for a
function handle `Afun`, including its stagnation detection, extra residual
checks and minimal-residual iterate selection.
"""
function _mpcg(Afun, b::AbstractVector, tol = nothing, maxit = nothing)
    n = length(b)
    if maxit === nothing
        maxit = min(n, 20)
    end
    maxit = max(maxit, 0)
    x = zeros(eltype(float(b)), n)
    if tol === nothing
        tol = 1e-6
    end
    warned = false
    epsT = eps()
    if tol <= epsT
        cheb_warn("MATLAB:pcg:tooSmallTolerance", "Input tol is smaller than eps.")
        warned = true
        tol = epsT
    elseif tol >= 1
        cheb_warn("MATLAB:pcg:tooBigTolerance", "Input tol is bigger than 1.")
        warned = true
        tol = 1 - epsT
    end
    n2b = norm(b)
    if n2b == 0
        return zeros(n), 0, 0.0, 0
    end
    flag = 1
    xmin = x
    imin = 0
    tolb = tol * n2b
    r = b .- Afun(x)
    normr = norm(r)
    normr_act = normr
    if normr <= tolb
        return x, 0, normr / n2b, 0
    end
    normrmin = normr
    rho = one(eltype(r))
    stag = 0
    moresteps = 0
    maxmsteps = min(fld(n, 50), 5, n - maxit)
    maxstagsteps = 3
    iter = 0
    ii = 0
    p = r
    for outer ii in 1:maxit
        z = r                     # (no preconditioner)
        rho1 = rho
        rho = dot(r, z)           # r' * z
        if rho == 0 || isinf(rho)
            flag = 4
            break
        end
        if ii == 1
            p = z
        else
            beta = rho / rho1
            if beta == 0 || isinf(beta)
                flag = 4
                break
            end
            p = z .+ beta .* p
        end
        q = Afun(p)
        pq = dot(p, q)            # p' * q
        if real(pq) <= 0 || isinf(pq)    # (MATLAB compares real parts)
            flag = 4
            break
        else
            alpha = rho / pq
        end
        if isinf(alpha)
            flag = 4
            break
        end
        # Check for stagnation of the method
        if norm(p) * abs(alpha) < epsT * norm(x)
            stag = stag + 1
        else
            stag = 0
        end
        x = x .+ alpha .* p       # form new iterate
        r = r .- alpha .* q
        normr = norm(r)
        normr_act = normr
        # check for convergence
        if normr <= tolb || stag >= maxstagsteps || moresteps != 0
            r = b .- Afun(x)
            normr_act = norm(r)
            if normr_act <= tolb
                flag = 0
                iter = ii
                break
            else
                if stag >= maxstagsteps && moresteps == 0
                    stag = 0
                end
                moresteps = moresteps + 1
                if moresteps >= maxmsteps
                    if !warned
                        cheb_warn("MATLAB:pcg:tooSmallTolerance",
                                  "Input tol may not be achievable by PCG.")
                    end
                    flag = 3
                    iter = ii
                    break
                end
            end
        end
        if normr_act < normrmin       # update minimal norm quantities
            normrmin = normr_act
            xmin = x
            imin = ii
        end
        if stag >= maxstagsteps
            flag = 3
            break
        end
    end
    if flag == 0
        relres = normr_act / n2b
    else
        r_comp = b .- Afun(xmin)
        if norm(r_comp) <= normr_act
            x = xmin
            iter = imin
            relres = norm(r_comp) / n2b
        else
            iter = ii
            relres = normr_act / n2b
        end
    end
    return x, flag, relres, iter
end

# ------------------------------------------------------------------ NUFFT2 --

"""
    f = chebfun_nufft2(c, x, y, tol=100*eps)

Port of @chebfun/nufft2.m: two-dimensional type-II NUFFT,
f(j) = sum_{k,l} c(k,l) exp(-2 pi i (y_j (k-1) + x_j (l-1))) for the points
(x, y) (arrays of the same size); returns an array of the size of `x`.
"""
function chebfun_nufft2(c::AbstractMatrix, x, y, tol = 100 * eps())
    xa = x isa Number ? fill(float(x), 1, 1) : x
    ya = y isa Number ? fill(float(y), 1, 1) : y
    M, N = size(xa, 1), size(xa, 2)
    if !(size(ya, 1) == M && size(ya, 2) == N)
        cheb_error("CHEBFUN:CHEBFUN:nufft2:SampleArrays",
                   "The dimensions of X and Y are not the same.")
    end
    m, n = size(c)
    xv = vec(xa)
    yv = vec(ya)

    # Find the closest equispaced grid point to x and y:
    xj = mround.(n .* xv) ./ n
    xt = Int.(mod.(mround.(n .* xv), n)) .+ 1
    yj = mround.(m .* yv) ./ m
    yt = Int.(mod.(mround.(m .* yv), m)) .+ 1

    # Low rank approximation for exp(-2*pi*1i*m*(y-yj)*(0:m-1)):
    er = m .* (yv .- yj)
    gam = norm(er, Inf)
    xi = log(log(10 / tol) / gam / 7)
    lw = xi - log(xi) + log(xi) / xi + 0.5 * log(xi)^2 / xi^2 - log(xi) / xi^2
    K1 = ceil(Int, 5 * gam * exp(lw))
    scl = exp.(-im * pi .* er)
    U1 = repeat(scl, 1, K1) .* (_ndct_ChebP(K1 - 1, er ./ gam) * _nufft_besselCoeffs(K1, gam))
    V1 = _ndct_ChebP(K1 - 1, 2 .* collect(0:m-1) ./ m .- 1)

    # Low rank approximation for exp(-2*pi*1i*n*(x-xj)*(0:n-1)):
    er = n .* (xv .- xj)
    gam = norm(er, Inf)
    xi = log(log(10 / tol) / gam / 7)
    lw = xi - log(xi) + log(xi) / xi + 0.5 * log(xi)^2 / xi^2 - log(xi) / xi^2
    K2 = ceil(Int, 5 * gam * exp(lw))
    scl = exp.(-im * pi .* er)
    U2 = repeat(scl, 1, K2) .* (_ndct_ChebP(K2 - 1, er ./ gam) * _nufft_besselCoeffs(K2, gam))
    V2 = _ndct_ChebP(K2 - 1, 2 .* collect(0:n-1) ./ n .- 1)

    # Compute the 2D NUFFT-II:
    f = zeros(ComplexF64, M * N)
    lin = yt .+ m .* (xt .- 1)
    for r in 1:K2
        Ar = transpose(_mfftdef(transpose(c) .* V2[:, r]))
        for s in 1:K1
            fj = _mfftdef(Ar .* V1[:, s])
            f = f .+ U1[:, s] .* fj[lin] .* U2[:, r]
        end
    end
    return reshape(f, M, N)
end
