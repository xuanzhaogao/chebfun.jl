"""
    data = plotregionData(u, userEps=eps, numpts=500)

Port of @chebtech/plotregionData.m: the Chebyshev ellipse of analyticity
implied by the length of `u` (fields boundary, xlim, ylim, auxiliary).
"""
function plotregionData(u::ChebTech, userEps = eps(), numpts::Integer = 500)
    u = simplify(u)
    c = exp.(2 * pi * im .* linspace(0, 1, numpts))
    rho = mexp(abs(mlog(userEps)) / length(u))
    data = MStruct()
    data.boundary = 0.5 .* (rho .* c .+ 1 ./ (rho .* c))
    a = rho + 1 / rho
    b = rho - 1 / rho
    data.xlim = [-1.1 * a, 1.1 * a]
    data.ylim = [-1.1 * b, 1.1 * b]
    data.auxiliary = zeros(0, 0)
    return data
end

"""
    plotregionData(u::TrigTech, userEps=eps)

Port of @trigtech/plotregionData.m: the strip of analyticity implied by the
length of u (boundary, xlim, ylim, auxiliary).
"""
function plotregionData(u::TrigTech, userEps = eps(), ignored = nothing)
    u = simplify(u)
    M = length(u)
    N = isodd(M) ? (M - 1) ÷ 2 : M ÷ 2 - 1
    a = im * mlog(1 / userEps) / (pi * N)
    return MStruct(boundary = [-1 + a; 1 + a; NaN; -1 - a; 1 - a],
                   xlim = [-1.1, 1.1],
                   ylim = [-1.1 * imag(a), 1.1 * imag(a)],
                   auxiliary = [-1 + a; -1 - a; NaN; 1 + a; 1 - a])
end

"""Port of @classicfun/plotregionData.m (data only)."""
plotregionData(u::ClassicFun, userEps = eps(), numpts = 500) =
    plotregionData(u.onefun, userEps, numpts)

"""Port of @singfun/plotregionData.m (not supported)."""
plotregionData(f::SingFun, varargin...) =
    cheb_error("CHEBFUN:SINGFUN:plotregionData:notSupported",
               "SINGFUN does notsupport PLOTREGIONDATA")
