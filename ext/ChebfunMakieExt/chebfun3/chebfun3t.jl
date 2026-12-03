"""
    absCoeffs, x, y, z = plotcoeffsData(f::ChebFun3t)

Data part of @chebfun3t/plotcoeffs.m: the indices and magnitudes of the
coefficients (zeros replaced as in MATLAB) (no graphics).
"""
function plotcoeffsData(f::ChebFun3t, varargin...)
    isempty(f) && return nothing
    absCoeffs = abs.(_c3as3(f.coeffs))
    vscl = f.vscale
    m, n, p = size(absCoeffs)
    x = vec([i for i in 1:m, j in 1:n, k in 1:p])
    y = vec([j for i in 1:m, j in 1:n, k in 1:p])
    z = vec([k for i in 1:m, j in 1:n, k in 1:p])
    if vscl > 0
        nz = absCoeffs[absCoeffs .!= 0]
        absCoeffs[absCoeffs .== 0] .= min(eps() * vscl, isempty(nz) ? Inf : minimum(nz))
    else
        absCoeffs = absCoeffs .+ eps()
    end
    return log10.(vec(absCoeffs)), x, y, z
end
