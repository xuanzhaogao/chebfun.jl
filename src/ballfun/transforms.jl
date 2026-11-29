# Port of @ballfun/coeffs2vals.m, vals2coeffs.m, coeffs3.m, simplify.m and
# the happiness check shared by the constructor and SIMPLIFY.

# ------------------------------------------------------------ FFT helpers ---
# MATLAB fft(X, n, dim) / ifft(X, n, dim) of a 3D array: all vectors along
# `dim` are transformed together (one mfft/mifft call, so that the conjugate
# symmetry test of ifft is made on the whole array, as MATLAB does).
function _ballfun_fftdim(X::AbstractArray, n, dim::Int, inverse::Bool)
    X = _ballfun_arr3(X)
    perm = dim == 1 ? (1, 2, 3) : dim == 2 ? (2, 1, 3) : (3, 1, 2)
    Y = dim == 1 ? X : permutedims(X, perm)
    s = size(Y)
    M = reshape(Y, s[1], s[2] * s[3])
    R = inverse ? _ballfun_mifftcols(M, n) : mfft(M, n, 1)
    Y = reshape(R, size(R, 1), s[2], s[3])
    return dim == 1 ? Y : permutedims(Y, invperm(perm))
end

# MATLAB ifft(M, n, 1) of a matrix, column by column (same results as
# `mifft(M, n, 1)`: the c2r transform is used iff all columns are conjugate
# symmetric), assembled without the quadratic cost of concatenating columns.
function _ballfun_mifftcols(M::AbstractMatrix, n)
    M = (n === nothing) ? M : (n <= size(M, 1) ? M[1:n, :] :
                                [M; zeros(eltype(M), n - size(M, 1), size(M, 2))])
    N = size(M, 1)
    nc = size(M, 2)
    sym = all(j -> _fft_isconjsym(view(M, :, j)), 1:nc)
    flag = sym ? "symmetric" : "nonsymmetric"
    R = Matrix{sym ? Float64 : ComplexF64}(undef, N, nc)
    for j in 1:nc
        R[:, j] = mifft(M[:, j], nothing, 1, flag)
    end
    return R
end

# Even/odd scaling (private function EVEN_ODD_FIX of coeffs2vals/vals2coeffs):
function _ballfun_even_odd_fix(n::Integer)
    if isodd(n)
        return [(-1.0)^k for k in (-(n - 1) ÷ 2):((n - 1) ÷ 2)]
    else
        return [(-1.0)^k for k in (-(n ÷ 2)):(n ÷ 2 - 1)]
    end
end

# ---------------------------------------------------------- coeffs2vals -----
"""
    VALS = coeffs2vals(BallFun, CFS)

Convert an array of Chebyshev--Fourier--Fourier coefficients to an array of
values (port of the static method `ballfun.coeffs2vals`).

`coeffs2vals(BallFun, CFS)` computes the values on a tensor-product doubled-up
spherical grid of a function that is represented by a
Chebyshev--Fourier--Fourier expansion with expansion coefficients CFS.

See also `vals2coeffs(BallFun, ...)`.
"""
function coeffs2vals(::Type{BallFun}, X::AbstractArray)
    if isempty(X)
        return X
    end
    X = _ballfun_arr3(X)
    m, n, p = size(X)

    # Faster approach, but code less readable:
    if m > 1
        X = copy(X)
        X[2:m-1, :, :] = X[2:m-1, :, :] ./ 2
        X = _ballfun_fftdim(cat(X, X[m-1:-1:2, :, :]; dims = 1), nothing, 1, false)
        X = X[m:-1:1, :, :]
    end

    scl_p = (n * p) .* _ballfun_even_odd_fix(p)
    scl_n = _ballfun_even_odd_fix(n)
    Enp = reshape(scl_n * transpose(scl_p), 1, n, p)

    X = _ballfun_fftdim(_ballfun_fftdim(ifftshift(ifftshift(X .* Enp, 2), 3), nothing, 2, true),
                        nothing, 3, true)
    return narrowreal(X)
end
coeffs2vals(::Type{BallFun}, X::Number) = coeffs2vals(BallFun, fill(X, 1, 1, 1))

# ---------------------------------------------------------- vals2coeffs -----
"""
    C = vals2coeffs(BallFun, VALS)

Convert an array of values to an array of coefficients in a
Chebyshev--Fourier--Fourier expansion (port of the static method
`ballfun.vals2coeffs`).

`vals2coeffs(BallFun, F)` computes the Chebyshev-Fourier-Fourier expansion
coefficients for the array of values F.  F is assumed to be sampled on a
doubled-up spherical grid of m-n-p points, where m corresponds to the radial
sampling at Chebyshev points from [-1,1], n corresponds to azimuthal sampling
at equally spaced points from (-pi,pi], and p corresponds to polar sampling
at equally spaced points from (-pi,pi].

See also `coeffs2vals(BallFun, ...)`.
"""
function vals2coeffs(::Type{BallFun}, X::AbstractArray)
    if isempty(X)
        return X
    end
    X = _ballfun_arr3(X)
    m, n, p = size(X)

    # Faster approach, but less readable code:
    if m > 1
        X = _ballfun_fftdim(cat(X[m:-1:2, :, :], X; dims = 1), 2 * (m - 1), 1, true)
        X = 2 .* X[1:m, :, :]
        X[1, :, :] = X[1, :, :] ./ 2
        X[m, :, :] = X[m, :, :] ./ 2
    end

    X = fftshift(fftshift(_ballfun_fftdim(_ballfun_fftdim(X, nothing, 2, false), nothing, 3, false), 2), 3)

    scl_p = (1 / n / p) .* _ballfun_even_odd_fix(p)
    scl_n = _ballfun_even_odd_fix(n)
    Enp = reshape(scl_n * transpose(scl_p), 1, n, p)
    X = X .* Enp
    return narrowreal(X)
end
vals2coeffs(::Type{BallFun}, X::Number) = vals2coeffs(BallFun, fill(X, 1, 1, 1))

# --------------------------------------------------------------- coeffs3 ----
"""
    C = coeffs3(f)
    C = coeffs3(f, m)
    C = coeffs3(f, m, n)
    C = coeffs3(f, m, n, p)

Chebyshev--Fourier--Fourier coefficients of a BALLFUN (port of
@ballfun/coeffs3.m).

`coeffs3(f)` returns the tensor of coefficients of f.  `coeffs3(f, m)`
returns the m x m x m tensor of coefficients (aliased or zero padded),
`coeffs3(f, m, n)` the m x n x n tensor and `coeffs3(f, m, n, p)` the
m x n x p tensor.
"""
function coeffs3(f::BallFun, m = nothing, n = nothing, p = nothing)
    if m === nothing
        return f.coeffs
    end
    if n === nothing
        n = m
        p = m
    elseif p === nothing
        p = n
    end
    m = Int(m); n = Int(n); p = Int(p)
    mf, nf, pf = size(f)
    F = f.coeffs
    G = zeros(eltype(F), m, n, pf)
    for k in 1:pf
        G[:, :, k] = alias(ChebTech2, permutedims(alias(TrigTech, permutedims(F[:, :, k]), n)), m)
    end
    G = permutedims(G, (3, 2, 1))
    C = zeros(eltype(G), p, n, m)
    for k in 1:m
        C[:, :, k] = alias(TrigTech, G[:, :, k], p)
    end
    C = permutedims(C, (3, 2, 1))
    return narrowreal(C)
end

# ------------------------------------------------------------ happiness -----
# Check the resolution of a tensor of coefficients along each direction
# (common part of BALLFUNHAPPINESS in constructor.m and of simplify.m).
function _ballfun_happiness(cfs::AbstractArray, vscl)
    acfs = abs.(cfs)
    r_cfs = vec(maximum(acfs; dims = (2, 3)))
    l_cfs = vec(maximum(acfs; dims = (1, 3)))
    t_cfs = vec(maximum(acfs; dims = (1, 2)))

    rTech = make(ChebTech2, ValsCoeffs(nothing, r_cfs))
    lTech = make(TrigTech, ValsCoeffs(nothing, l_cfs))
    tTech = make(TrigTech, ValsCoeffs(nothing, t_cfs))

    rvals = coeffs2vals(ChebTech2, rTech.coeffs)
    rdata = MStruct(vscale = vscl, hscale = 1)
    lvals = coeffs2vals(TrigTech, lTech.coeffs)
    ldata = MStruct(vscale = vscl, hscale = 1)
    tvals = coeffs2vals(TrigTech, tTech.coeffs)
    tdata = MStruct(vscale = vscl, hscale = 1)

    # Check happiness along each slice:
    resolved_r, cutoff_r = happinessCheck(rTech, nothing, rvals, rdata)
    resolved_l, cutoff_l = happinessCheck(lTech, nothing, lvals, ldata)
    resolved_t, cutoff_t = happinessCheck(tTech, nothing, tvals, tdata)
    return (Bool(resolved_r), Bool(resolved_l), Bool(resolved_t)),
           (Int(cutoff_r), Int(cutoff_l), Int(cutoff_t))
end

# Chop the coefficients to the cutoffs in the resolved directions.
function _ballfun_chop(cfs::AbstractArray, resolved, cutoffs)
    if resolved[1]
        cfs = cfs[1:cutoffs[1], :, :]
    end
    n = size(cfs, 2)
    mid = n ÷ 2 + 1
    if resolved[2]
        c = cutoffs[2]
        cfs = cfs[:, mid-c÷2:mid+c-c÷2-1, :]
    end
    p = size(cfs, 3)
    mid = p ÷ 2 + 1
    if resolved[3]
        c = cutoffs[3]
        cfs = cfs[:, :, mid-c÷2:mid+c-c÷2-1]
    end
    return cfs
end

# -------------------------------------------------------------- simplify ----
"""
    g = simplify(f)

Simplify a BALLFUN (port of @ballfun/simplify.m): compress the
representation of f to the minimal number of Chebyshev--Fourier--Fourier
coefficients needed to resolve it to machine precision (the happiness check
is applied along the r, lambda and theta directions).
"""
function simplify(f::BallFun, pref = nothing)
    if isempty(f)
        return f
    end
    cfs = f.coeffs
    vals = coeffs2vals(BallFun, cfs)
    vscl = max(1, maximum(abs, vals))

    resolved, cutoffs = _ballfun_happiness(cfs, vscl)
    cfs = _ballfun_chop(cfs, resolved, cutoffs)

    f = copy(f)
    f.coeffs = cfs
    return f
end
