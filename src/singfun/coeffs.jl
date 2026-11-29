# Coefficients of SINGFUNs.  Ports of @singfun/chebcoeffs.m, legcoeffs.m and
# jaccoeffs.m.

"""
    chebcoeffs(f::SingFun, N, kind=1)

Port of @singfun/chebcoeffs.m: the first `N` Chebyshev coefficients (of the
first `kind = 1` or second `kind = 2` kind) of `f`, computed with
Jacobi-weighted Clenshaw-Curtis moments and fast Toeplitz/Hankel products.
Returns a Vector.
"""
function chebcoeffs(f::SingFun, N = nothing, kind = nothing)
    if any(f.exponents .<= -0.5)
        cheb_error("CHEBFUN:SINGFUN:chebcoeffs:notIntegrable",
                   "F does not have a well-defined Chebyshev expansion.")
    end
    if _isemptyval(N)
        cheb_error("CHEBFUN:SINGFUN:chebcoeffs:input",
                   "F does not have a finite Chebyshev series. Please input N.")
    end
    if _isemptyval(kind)
        kind = 1
    end
    N = Int(N)

    if kind == 1
        if f.smoothPart isa ChebTech
            # Modified moments of the weight (1+x)^(a-1/2) (1-x)^(b-1/2):
            n = length(f)
            exps = f.exponents .- [0.5, 0.5]
            w = _singfun_jacobiMoments(exps[1], exps[2], n + N - 1)
            b = 0.5 .* [vec(get(f, :coeffs)); zeros(N - 1)]
            out = _sf_fastToeplitzMult(b, w) .+ _sf_fastHankelMult(b, w) .- w[1] .* b
            out = out[1:N]
        else
            out = zeros(promote_type(eltype(get(f, :coeffs)), Float64), N)
            T = typeof(f.smoothPart)
            for k in 0:(N-1)
                Tk = make(T, x -> cos(k * acos(x)))
                g = singfun_smoothFun2SingFun(times(f, Tk))
                g.exponents = g.exponents .- [0.5, 0.5]
                out[k+1] = sum(g)
            end
        end
        out[1] = out[1] / 2
        out = (2 / pi) .* out
    elseif kind == 2
        out = chebtech_chebTcoeffs2chebUcoeffs(reshape(chebcoeffs(f, N + 2, 1), :, 1))
        out = vec(out[1:N, :])
    else
        cheb_error("CHEBFUN:SINGFUN:chebcoeffs:badKind", "'kind' input must be 1 or 2.")
    end
    return out
end

# Fast multiplication with a Chebyshev Toeplitz matrix (subfunction
# fastToeplitzMult(a, b) of chebcoeffs.m, two-argument form).
function _sf_fastToeplitzMult(a, x)
    a = copy(a)
    a[1] = 2 * a[1]
    b = a
    n = length(a)
    return _sf_fftconv([a; 0; reverse(b[2:end])], [x; zeros(n)], n)
end

# Fast multiplication with a Hankel matrix (subfunction fastHankelMult(a, b)
# of chebcoeffs.m, two-argument form).
function _sf_fastHankelMult(a, x)
    n = length(x)
    b = [a[end]; zeros(n - 1)]
    n = length(x)
    return _sf_fftconv([b; 0; a[1:end-1]], [reverse(x); zeros(n)], n)
end

# MATLAB p = ifft(fft(u) .* fft(v)); y = p(1:n).  For real data MATLAB's ifft
# returns a real result (conjugate-symmetric input), i.e. an r2c/c2r
# convolution.
function _sf_fftconv(u, v, n)
    if isreal(u) && isreal(v)
        p = irfft(rfft(float.(real(u))) .* rfft(float.(real(v))), length(u))
    else
        p = ifft(fft(complex.(float.(u))) .* fft(complex.(float.(v))))
    end
    return p[1:n]
end

"""Port of @singfun/legcoeffs.m (not supported for SINGFUNs)."""
legcoeffs(f::SingFun, varargin...) =
    cheb_error("CHEBFUN:SINGFUN:legcoeffs:nosupport",
               "LEGCOEFFS does not support SINGFUN objects.")

"""Port of @singfun/jaccoeffs.m (not supported for SINGFUNs)."""
jaccoeffs(f::SingFun, varargin...) =
    cheb_error("CHEBFUN:SINGFUN:jaccoeffs:nosupport",
               "JACCOEFFS does not support SINGFUN objects.")
