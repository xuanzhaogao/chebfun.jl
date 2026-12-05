# Port of leg2cheb.m.

"""
    c_cheb = leg2cheb(c_leg)
    c_cheb = leg2cheb(c_leg, "norm")       (orthonormal Legendre polynomials)
    c      = leg2cheb(c_leg, "trans")      (transpose of the LEG2CHEB operator)

Port of leg2cheb.m: convert the Legendre coefficients `c_leg` (Vector or
n x m Matrix, one column per function) to Chebyshev coefficients.  Options
are matched on their first 4 characters, as in MATLAB.  Direct method for
N <= 512, the fast Toeplitz/Hankel algorithm of Townsend, Webb & Olver
otherwise.
"""
function leg2cheb(c_leg::AbstractVecOrMat, varargin...)
    C = _tomat(c_leg)
    N = size(C, 1)
    normalize = _cheb2leg_hasopt(varargin, "normalize", 4)
    trans = _cheb2leg_hasopt(varargin, "trans", 4)
    if N >= 2
        native = _basis_convert(:leg2cheb, C; normleg=normalize, trans)
        native === nothing || return _fromat(native, c_leg)
    end
    if normalize
        C = C .* sqrt.(collect(0:N-1) .+ 1 / 2)
    end

    if N < 2
        c_cheb = C
    elseif N <= 512     # Use direct algorithm:
        L = _leg2cheb_legvandermonde(N - 1, cos.(pi .* collect(0:(N-1)) ./ (N - 1)))
        if !trans
            c_cheb = _leg2cheb_idct1(L * C)
        else
            c_cheb = transpose(L) * _leg2cheb_idct1(C)
        end
    else
        c_cheb = _leg2cheb_fast(C, trans)
    end
    return _fromat(c_cheb, c_leg)
end

function _leg2cheb_fast(c_leg, trans)
    N, n = size(c_leg)                  # Number of columns.
    isrealdata = isreal(c_leg)

    # Compute Lambda(z) = Gamma(z+1/2) / Gamma(z+1) for z = 0, 1/2, 1, ...
    vals = [sqrt(pi); 2 / sqrt(pi); zeros(2 * N - 2)]
    for i in 2:2:2*(N-1)
        vals[i+1] = vals[i-1] * (1 - 1 / i)
        vals[i+2] = vals[i] * (1 - 1 / (i + 1))
    end

    # Cholesky decomposition of the Hankel part:
    d = vals[1:2:2*N]                  # Diagonal of Hankel matrix.
    pivotValues = Float64[]            # Store Cholesky pivots.
    C = zeros(N, 0)                    # Store Cholesky columns.
    tol = 1e-14                        # Tolerance of low rank approx.
    mx, idx = mfindmax(d)              # Max on diagonal, first Cholesky pivot.
    while mx > tol
        newCol = vals[idx:idx+N-1]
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
    T_row1 = vals[1:N]
    T_row1[2:2:end] .= 0
    Z = zeros(N)
    if !trans
        a = mfft([T_row1[1]; Z; T_row1[N:-1:2]])
    else
        a = mfft([T_row1[1:N]; Z])
        c_leg = 2 / pi .* c_leg
        c_leg[1, :] = c_leg[1, :] ./ 2
    end

    c_cheb = zeros(promote_type(Float64, eltype(c_leg)), N, n)
    for k in 1:n
        tmp1 = C .* c_leg[:, k]
        f1 = mfft(tmp1, 2 * N, 1)   # fft(tmp1, 2*N)
        tmp2 = f1 .* a
        b = _cheb2leg_ifft(tmp2, isrealdata)
        c_cheb[:, k] = vec(sum(b[1:N, :] .* C; dims = 2))
    end

    if !trans
        c_cheb = 2 / pi .* c_cheb
        c_cheb[1, :] = c_cheb[1, :] ./ 2
    end
    return c_cheb
end

function _leg2cheb_legvandermonde(N, x)
    #LEGVANDERMONDE   Legendre Vandermonde matrix.
    Pm2 = 1.0
    Pm1 = x                                  # Initialise.
    L = zeros(length(x), N + 1)              # Vandermonde matrix.
    L[:, 1] = 1 .+ 0 .* x
    L[:, 2] = x                              # P_0 and P_1.
    for n in 1:N-1                           # Recurrence relation:
        P = (2 - 1 / (n + 1)) .* Pm1 .* x .- (1 - 1 / (n + 1)) .* Pm2
        Pm2 = Pm1
        Pm1 = P
        L[:, 2+n] = P
    end
    return L
end

function _leg2cheb_idct1(v)
    c = chebfun_idct(v, 1)                   # IDCT-I
    rows = unique([1, size(c, 1)])
    c[rows, :] = 0.5 .* c[rows, :]           # Scale.
    return c
end
