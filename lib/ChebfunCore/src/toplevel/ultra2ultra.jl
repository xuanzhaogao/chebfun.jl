# Port of ultra2ultra.m and ultracoeffs.m.

"""
    c = ultra2ultra(c, lam_in, lam_out)

Port of ultra2ultra.m: convert ultraspherical (Gegenbauer) coefficients with
parameter `lam_in` to coefficients with parameter `lam_out` (via jac2jac).
"""
function ultra2ultra(c::AbstractVecOrMat, lam_in::Real, lam_out::Real)
    C = _tomat(c)
    n = size(C, 1) - 1
    n <= 0 && return _fromat(C, c)
    if isfinite(lam_in) && isfinite(lam_out) && lam_in > 0 && lam_out > 0
        native = _basis_convert(:ultra2ultra, C, lam_in, lam_out)
        native === nothing || return _fromat(native, c)
    end
    C = C ./ _ultra2ultra_scl(lam_in, n)
    C = jac2jac(C, lam_in - 0.5, lam_in - 0.5, lam_out - 0.5, lam_out - 0.5)
    C = C .* _ultra2ultra_scl(lam_out, n)
    return _fromat(C, c)
end

function _ultra2ultra_scl(lam, n)
    #SCL   Scaling between Jacobi (lam-1/2, lam-1/2) and Gegenbauer lam.
    if lam == 0
        nn = collect(0:n-1)
        return [1; cumprod((nn .+ 0.5) ./ (nn .+ 1))]
    else
        nn = collect(0:n)
        return (gamma(2 * lam) / gamma(lam + 0.5)) .*
               exp.(loggamma.(lam + 0.5 .+ nn) .- loggamma.(2 * lam .+ nn))
    end
end

"""
    c = ultracoeffs(f, lam)
    c = ultracoeffs(f, n, lam)

Port of ultracoeffs.m: the first `n` (default: length(f)) ultraspherical
coefficients (parameter `lam`) of the chebfun `f`.  Relies on the chebfun
methods `legcoeffs`, `chebcoeffs` and `jaccoeffs` (component chebfun).
"""
function ultracoeffs(f, n, lam = nothing)
    if lam === nothing
        lam = n
        n = nothing
    end
    if lam <= 0
        cheb_error("CHEBFUN:chebfun:ultrapoly:invalidLam",
                   "Ultraspherical polynomials are not defined for lambda <= 0.")
    elseif lam == 0.5
        return legcoeffs(f, n)
    elseif lam == 1
        return chebcoeffs(f, n, "kind", 2)
    end
    ab = lam - 0.5
    c = jaccoeffs(f, n, ab, ab)
    n = size(c, 1) - 1
    nn = collect(0:n)
    scl = (gamma(2 * lam) / gamma(lam + 0.5)) .*
          exp.(loggamma.(lam + 0.5 .+ nn) .- loggamma.(2 * lam .+ nn))
    return scl .* c
end
