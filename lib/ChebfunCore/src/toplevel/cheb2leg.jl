# Port of cheb2leg.m.

# MATLAB `any(strncmpi(varargin, ref, n))`: true if some string argument
# agrees with `ref` in its first n characters (case-insensitive).
function _cheb2leg_hasopt(args, ref::AbstractString, n::Integer)
    for a in args
        if a isa AbstractString || a isa Symbol
            s = String(a)
            if length(s) >= n && length(ref) >= n &&
               lowercase(first(s, n)) == lowercase(first(ref, n))
                return true
            end
        end
    end
    return false
end

# Real part of an inverse FFT when MATLAB's ifft returns real output (the
# data are conjugate symmetric because everything involved is real).
_cheb2leg_ifft(x, isrealdata::Bool) = isrealdata ? real(mifft(x, nothing, 1)) : mifft(x, nothing, 1)

"""
    c_leg = cheb2leg(c_cheb)
    c_leg = cheb2leg(c_cheb, "norm")

Port of cheb2leg.m: convert the Chebyshev coefficients `c_cheb` (Vector or
n x m Matrix, one column per function) to Legendre coefficients.  With the
option `"norm"` (any string starting with "norm"), the Legendre polynomials
are normalised to be orthonormal.  Direct O(N^2) method for N < 513, the fast
Toeplitz/Hankel algorithm of Townsend, Webb & Olver otherwise.
"""
function cheb2leg(c_cheb::AbstractVecOrMat, varargin...)
    normalize = _cheb2leg_hasopt(varargin, "normalize", 4)
    C = _tomat(c_cheb)
    N = size(C, 1)
    N < 2 && return _fromat(C, c_cheb)
    native = _basis_convert(:cheb2leg, C; normleg=normalize)
    native === nothing || return _fromat(native, c_cheb)
    if N < 513     # <-- determined experimentally
        c_leg = _cheb2leg_direct(C, normalize)
    else
        c_leg = _cheb2leg_fast(C, normalize)
    end
    return _fromat(c_leg, c_cheb)
end

function _cheb2leg_fast(c_cheb, normalize)
    N, n = size(c_cheb)
    isrealdata = isreal(c_cheb)

    # Compute Lambda(z) = Gamma(z+1/2) / Gamma(z+1) for z = 0, 1/2, 1, ...
    vals = [sqrt(pi); 2 / sqrt(pi); zeros(2 * N - 2)]
    for i in 2:2:2*(N-1)
        vals[i+1] = vals[i-1] * (1 - 1 / i)
        vals[i+2] = vals[i] * (1 - 1 / (i + 1))
    end

    # First row of the upper-triangular matrix:
    num = collect(0.0:N-1)
    l1 = [1; 1; vals[1:N-2]] ./ num
    l2 = [1; vals[1:N-1]] ./ (num .+ 1)
    L_row1 = (-0.5 .* num) .* l1 .* l2
    L_row1[2:2:end] .= 0
    L_row1[1] = 1

    # Cholesky decomposition of the Hankel part:
    num = collect(1.0:N-1)
    d = vals[2 .* (1:N-1)] .* (num .^ 2 ./ (2 .* num .+ 1))
    pivotValues = Float64[]          # Store Cholesky pivots.
    C = zeros(N - 1, 0)              # Store Cholesky columns.
    tol = 1e-14 * log(N)             # Tolerance of low rank approx.
    mx, idx = mfindmax(d)            # Max on diagonal (first Cholesky pivot).
    while mx > tol
        newCol = vals[idx+1:idx+N-1] .* (num .* num[idx] ./ (idx .+ num .+ 1))
        if size(C, 2) > 0
            newCol = newCol .- C * (C[idx, :] .* pivotValues)
        end
        push!(pivotValues, 1 / mx)                   # Append pivotValues.
        C = [C newCol]                               # Append newCol to C.
        d = d .- newCol .^ 2 ./ mx                   # Update diagonal.
        mx, idx = mfindmax(d)                        # Find next pivot.
    end
    C = C .* transpose(sqrt.(pivotValues))           # Share out scaling.

    # Toeplitz part:
    T_row2 = [0; 0; vals[1:N-3]] ./ (num .- 1)
    T_row2[[1; 2:2:length(T_row2)]] .= 0
    d = 0.5 * sqrt(pi) ./ vals[3:2:2*N]

    c_leg = zeros(promote_type(Float64, eltype(c_cheb)), N, n)
    scl = (num .+ 1 / 2) ./ num
    Z = zeros(N)
    a = mfft([Z; T_row2[end:-1:2]])
    for k in 1:n
        tmp1 = C .* (-c_cheb[2:end, k])
        f1 = mfft(tmp1, 2 * N - 2, 1)                  # fft(tmp1, 2*N-2)
        tmp2 = f1 .* a
        b = _cheb2leg_ifft(tmp2, isrealdata)
        b = b[1:N-1, :]
        c_leg[2:end, k] = vec(sum(C .* b; dims = 2))
    end
    c_leg[2:end, :] = scl .* c_leg[2:end, :] .+ d .* c_cheb[2:end, :]
    c_leg[1, :] = transpose(L_row1) * c_cheb

    if normalize
        c_leg = c_leg .* (1 ./ sqrt.(collect(0:N-1) .+ 0.5))
    end
    return c_leg
end

function _cheb2leg_direct(c_cheb, normalize)
    N, m = size(c_cheb)                  # Number of columns.
    N = N - 1                            # Degree of polynomial.
    x = cos.(0.5 .* pi .* collect(0:2*N) ./ N)   # 2*N+1 Chebyshev grid (reversed order).
    f = _cheb2leg_dct1([c_cheb; zeros(N, m)])    # Values on 2*N+1 Chebyshev grid.
    w = quadwts(ChebTech2, 2 * N + 1)            # Clenshaw-Curtis quadrature weights.
    Pm2 = 1.0
    Pm1 = x                              # Initialise.
    L = zeros(2 * N + 1, N + 1)          # Vandermonde matrix.
    L[:, 1] = 1 .+ 0 .* x
    L[:, 2] = x                          # P_0 and P_1.
    for k in 1:N-1                       # Recurrence relation:
        P = (2 - 1 / (k + 1)) .* Pm1 .* x .- (1 - 1 / (k + 1)) .* Pm2
        Pm2 = Pm1
        Pm1 = P
        L[:, 2+k] = P
    end
    scale = (2 .* collect(0:N) .+ 1) ./ 2          # Scaling in coefficients [NIST, (18.3.1)].
    c_leg = (transpose(L) * (f .* w)) .* scale     # Legendre coeffs.
    if normalize
        c_leg = c_leg .* (1 ./ sqrt.(collect(0:N) .+ 0.5))
    end
    return c_leg
end

function _cheb2leg_dct1(c)
    c = copy(c)
    rows = unique([1, size(c, 1)])
    c[rows, :] = 2 .* c[rows, :]           # Scale.
    return chebfun_dct(c, 1)               # DCT-I.
end
