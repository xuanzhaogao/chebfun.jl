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

    V, lam, iseven_ = _pswf_coefficients(Nv, c)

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
