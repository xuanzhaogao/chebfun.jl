# Plot data of BALLFUN and BALLFUNV objects: the data parts of
# @ballfun/plot.m, surf.m, slice.m, plotcoeffs.m and @ballfunv/quiver.m,
# quiver3.m. These functions return the arrays used by the BallFun graphics
# entry points in plotting.jl (surfaces: `x`, `y`, `z` and color data `C`).

# Plotting sizes (common part of the plot functions): at least 25 x 28 x 28,
# m = 1 mod 6, n and p multiples of 4.
function _ballfun_plotsizes(f::BallFun)
    m, n, p = size(f)
    m = 25 * (m < 25) + m * (m >= 25)
    n = 28 * (n < 28) + n * (n >= 28)
    p = 28 * (p < 28) + p * (p >= 28)
    m = m + mod(1 - mod(m, 6), 6)
    n = n + mod(4 - mod(n, 4), 4)
    p = p + mod(4 - mod(p, 4), 4)
    return m, n, p
end

_ballfun_surf(x, y, z, C) = MStruct(x = x, y = y, z = z, C = C)
const _BALLFUN_DEFAULTOPTS = Any["facecolor", "interp", "edgecolor", "none"]

"""
    data = plotData(f::BallFun)
    data = plotData(f::BallFun, "WedgeAz")
    data = plotData(f::BallFun, "WedgePol")

Data of PLOT(F) for a BALLFUN (port of the data part of @ballfun/plot.m and
surf.m): an MStruct with a field `surfaces` (a vector of MStructs with fields
`x`, `y`, `z`, `C`: the surfaces MATLAB draws with SURF) and `options`
(the default surface options).

`plotData(f)` gives the slices of the ball at two polar angles, one radius
(the Chebyshev point closest to r = 0.5) and two azimuthal angles;
"WedgeAz" the ball with an azimuthal wedge removed; "WedgePol" the ball with a
polar wedge removed.
The default plot uses the real part of f. The wedge plots require real
surface samples.
"""
function plotData(f::BallFun, varargin...)
    if isempty(f)
        cheb_error("CHEBFUN:BALLFUN:plot:isempty", "Function is empty.")
    end
    if f.isReal == false
        cheb_warn("CHEBFUN:BALLFUN:plot:isReal", "Function is not real, plotting the real part.")
    end
    nargin = 1 + length(varargin)
    if nargin == 1
        S = _ballfun_plotBall(f)
    elseif nargin == 2 && _ballfun_streqi(varargin[1], "wedgeaz")
        S = _ballfun_plotWedgeAz(f)
    elseif nargin == 2 && _ballfun_streqi(varargin[1], "wedgepol")
        S = _ballfun_plotWedgePol(f)
    else
        cheb_error("CHEBFUN:BALLFUN:plot:input", "Invalid input arguments")
    end
    return MStruct(surfaces = S, options = copy(_BALLFUN_DEFAULTOPTS))
end

"""
    data = surfData(f::BallFun, ...)

Data of SURF(F) for a BALLFUN (port of @ballfun/surf.m): `plotData(f, ...)`.
"""
surfData(f::BallFun, varargin...) = plotData(f, varargin...)

# The slices of plotBall (plot.m).  The slice planes are grid planes, so the
# values of MATLAB's SLICE are the grid values.
function _ballfun_plotBall(f::BallFun)
    m, n, p = _ballfun_plotsizes(f)

    # Evaluate the function on a grid
    F = coeffs3(f, m, n, p)
    ff = real.(coeffs2vals(BallFun, F))
    ff = permutedims(ff, (1, 3, 2))

    # Grid (the polar angle is converted to an elevation angle)
    r = chebpts(m)
    lam = [pi .* trigpts(n); pi]
    th = [pi .* trigpts(p); pi] .- pi / 2
    r = r[m÷2+1:end]
    th = th[p÷2+1:end]
    ff = ff[m÷2+1:end, [1; collect(p:-1:p÷2+1)], :]
    ff = cat(ff, ff[:, :, 1:1]; dims = 3)

    # Slices
    idr = argmin(abs.(r .- 0.5))
    jth = [1, p ÷ 4 + 1]
    klam = [1, n ÷ 4 + 1]

    S = MStruct[]
    sph(az, el, rr) = (rr * cos(el) * cos(az), rr * cos(el) * sin(az), rr * sin(el))
    # Slices at constant elevation (surfaces over (r, lambda)):
    for j in jth
        P = [sph(lam[k], th[j], r[i]) for i in eachindex(r), k in eachindex(lam)]
        push!(S, _ballfun_surf(first.(P), getindex.(P, 2), last.(P), ff[:, j, :]))
    end
    # Slice at constant radius (surface over (theta, lambda)):
    P = [sph(lam[k], th[j], r[idr]) for j in eachindex(th), k in eachindex(lam)]
    push!(S, _ballfun_surf(first.(P), getindex.(P, 2), last.(P), ff[idr, :, :]))
    # Slices at constant azimuth (surfaces over (r, theta)):
    for k in klam
        P = [sph(lam[k], th[j], r[i]) for i in eachindex(r), j in eachindex(th)]
        push!(S, _ballfun_surf(first.(P), getindex.(P, 2), last.(P), ff[:, :, k]))
    end
    return S
end

function _ballfun_wedge_surface(x, y, z, C)
    isreal(C) || cheb_error("MATLAB:surfchk:ComplexData", "X, Y, Z, and C cannot be complex.")
    return _ballfun_surf(x, y, z, C)
end

# The surfaces of plotWedgeAz (plot.m).
function _ballfun_plotWedgeAz(f::BallFun)
    az_intvl = [-pi / 2, pi]
    m, n, p = _ballfun_plotsizes(f)
    S = MStruct[]

    # Plot the boundary
    lam = linspace(az_intvl[1], az_intvl[2], n)
    th = linspace(0, pi, p)
    ff = permutedims(fevalm(f, 1, lam, th), (3, 2, 1))[:, :, 1]
    push!(S, _ballfun_wedge_surface(sin.(th) * transpose(cos.(lam)), sin.(th) * transpose(sin.(lam)),
                                   cos.(th) * ones(1, n), ff))

    # Plot the two sides of the wedge
    r = chebpts(m)
    r = r[m÷2+1:end]
    for l in (lam[1], lam[end])
        ff = permutedims(fevalm(f, r, l, th), (1, 3, 2))[:, :, 1]
        push!(S, _ballfun_wedge_surface(r * transpose(sin.(th) .* cos(l)),
                                       r * transpose(sin.(th) .* sin(l)), r * transpose(cos.(th)), ff))
    end
    return S
end

# The surfaces of plotWedgePol (plot.m).
function _ballfun_plotWedgePol(f::BallFun)
    pol_intvl = [pi / 2, pi]
    az_intvl = [0, pi]
    m, n, p = _ballfun_plotsizes(f)
    S = MStruct[]

    # Plot the boundary (lower hemisphere)
    lam = linspace(-pi, pi, n)
    th = linspace(pol_intvl[1], pol_intvl[2], p)
    ff = permutedims(fevalm(f, 1, lam, th), (3, 2, 1))[:, :, 1]
    push!(S, _ballfun_wedge_surface(sin.(th) * transpose(cos.(lam)), sin.(th) * transpose(sin.(lam)),
                                   cos.(th) * ones(1, n), ff))

    # Plot the boundary (upper hemisphere, without the wedge)
    lam = linspace(az_intvl[1], az_intvl[2], n)
    th = linspace(0, pol_intvl[1], p)
    ff = permutedims(fevalm(f, 1, lam, th), (3, 2, 1))[:, :, 1]
    push!(S, _ballfun_wedge_surface(sin.(th) * transpose(cos.(lam)), sin.(th) * transpose(sin.(lam)),
                                   cos.(th) * ones(1, n), ff))

    # Plot the two vertical sides of the wedge
    r = chebpts(m)
    r = r[m÷2+1:end]
    th = linspace(0, pol_intvl[1], p)
    for l in (lam[1], lam[end])
        ff = permutedims(fevalm(f, r, l, th), (1, 3, 2))[:, :, 1]
        push!(S, _ballfun_wedge_surface(r * transpose(sin.(th) .* cos(l)),
                                       r * transpose(sin.(th) .* sin(l)), r * transpose(cos.(th)), ff))
    end

    # Plot the horizontal side of the wedge
    lam = linspace(-pi, pi, p)
    ff = fevalm(f, r, lam, pol_intvl[1])[:, :, 1]
    push!(S, _ballfun_wedge_surface(r * transpose(sin(pol_intvl[1]) .* cos.(lam)),
                                   r * transpose(sin(pol_intvl[1]) .* sin.(lam)),
                                   r * cos(pol_intvl[1]) * ones(1, length(lam)), ff))
    return S
end

"""
    data = sliceData(f::BallFun)

Data of SLICE(F) for a BALLFUN (port of the data part of @ballfun/slice.m):
an MStruct with the field `surfaces` (the slices of the ball by the planes
x = 0 (two halves), y = 0 (two halves) and z = 0, colored by the real part
of f) and `options`.
"""
function sliceData(f::BallFun)
    if isempty(f)
        cheb_error("CHEBFUN:BALLFUN:slice:isempty", "Function is empty.")
    end
    if f.isReal == false
        cheb_warn("CHEBFUN:BALLFUN:slice:isReal", "Function is not real, plotting the real part.")
    end
    m, n, p = _ballfun_plotsizes(f)

    # Define the grid
    r = chebpts(m)
    r = r[m÷2+1:end]
    lam = linspace(-pi, pi, n)
    th = linspace(0, pi, p)
    S = MStruct[]
    Z = zeros(length(r), length(th))

    # Plane x = 0
    ff = real.(permutedims(fevalm(f, r, -pi / 2, th), (1, 3, 2))[:, :, 1])
    push!(S, _ballfun_surf(Z, -r * transpose(sin.(th)), r * transpose(cos.(th)), ff))
    ff = real.(permutedims(fevalm(f, r, pi / 2, th), (1, 3, 2))[:, :, 1])
    push!(S, _ballfun_surf(Z, r * transpose(sin.(th)), r * transpose(cos.(th)), ff))

    # Plane y = 0
    ff = real.(permutedims(fevalm(f, r, pi, th), (1, 3, 2))[:, :, 1])
    push!(S, _ballfun_surf(-r * transpose(sin.(th)), Z, r * transpose(cos.(th)), ff))
    ff = real.(permutedims(fevalm(f, r, 0, th), (1, 3, 2))[:, :, 1])
    push!(S, _ballfun_surf(r * transpose(sin.(th)), Z, r * transpose(cos.(th)), ff))

    # Plane z = 0
    ff = real.(fevalm(f, r, lam, pi / 2)[:, :, 1])
    push!(S, _ballfun_surf(r * transpose(cos.(lam)), r * transpose(sin.(lam)),
                           zeros(length(r), length(lam)), ff))
    return MStruct(surfaces = S, options = copy(_BALLFUN_DEFAULTOPTS))
end

"""
    data = plotcoeffsData(f::BallFun)

Data of PLOTCOEFFS(F) for a BALLFUN (port of the data part of
@ballfun/plotcoeffs.m): an MStruct with the CHEBFUNs `r` (maximum absolute
values of the coefficients in the radial direction, a Chebyshev series),
`lambda` and `theta` (the same in the azimuthal and polar directions,
trigonometric series on [-pi, pi]), whose coefficients PLOTCOEFFS displays.
"""
function plotcoeffsData(f::BallFun)
    if isempty(f)
        return MStruct()
    end
    acfs = abs.(f.coeffs)
    r_cfs = vec(maximum(acfs; dims = (2, 3)))
    rr = chebfun(r_cfs, "coeffs")
    l_cfs = vec(maximum(acfs; dims = (1, 3)))
    ll = chebfun(l_cfs, [-pi, pi], "coeffs", "trig")
    t_cfs = vec(maximum(acfs; dims = (1, 2)))
    tt = chebfun(t_cfs, [-pi, pi], "coeffs", "trig")
    return MStruct(r = rr, lambda = ll, theta = tt)
end

"""
    data = quiverData(v::BallFunv, ...)
    data = quiverData(v, "numpts", n)
    data = quiverData(v, scale)

Data of QUIVER(V) / QUIVER3(V) for a BALLFUNV (port of the data part of
@ballfunv/quiver.m): an MStruct with the arrow positions `x`, `y`, `z`, the
vector components `u`, `v`, `w` (real parts), the `scale` (default 2.5),
the remaining plotting `options` and `color` (whether arrows are colored by
magnitude; then `mags` holds the magnitudes).
"""
function quiverData(v::BallFunv, varargin...)
    if isempty(v)
        isVempty = true
    else
        isVempty = any(isempty, v.comp)
    end
    if isVempty
        cheb_error("CHEBFUN:BALLFUNV:quiver:isempty", "ballfunv must not have an empty component.")
    end

    # Default parameters
    numpts = 25
    scale = 2.5
    argin = Any[]
    color = true
    args = Any[varargin...]
    while !isempty(args)
        arg = popfirst!(args)
        if _ballfun_streqi(arg, "numpts")
            numpts = popfirst!(args)
        elseif _ballfun_streqi(arg, "color")
            color = false
            push!(argin, arg, popfirst!(args))
        elseif _ballfun_quiver_color_token(arg)
            color = false
            push!(argin, arg)
        elseif _ballfun_isnum(arg) && !(arg isa Union{Bool,AbstractArray{Bool}})
            scale = arg
        else
            push!(argin, arg)
        end
    end

    m = Int(numpts); n = m; p = m
    r = chebpts(m)
    r = r[m÷2+1:end]
    m = length(r)

    Vxx = ComplexF64[]; Vyy = ComplexF64[]; Vzz = ComplexF64[]
    xx = Float64[]; yy = Float64[]; zz = Float64[]
    for i in 1:m
        # Number of points in theta
        Nth = max(ceil(Int, p * r[i] / 2), 1)
        th_i = linspace(0, pi, Nth)
        for k in 1:Nth
            # Number of points in lambda
            Dth = min(th_i[k], abs(th_i[k] - pi))
            Nlam = max(ceil(Int, n * r[i] * Dth * 2 / pi), 1)
            lam_i = trigpts(Nlam) .* pi
            VX, VY, VZ = fevalm(v, r[i], lam_i, th_i[k])
            append!(Vxx, vec(VX[1, :, 1]))
            append!(Vyy, vec(VY[1, :, 1]))
            append!(Vzz, vec(VZ[1, :, 1]))
            append!(xx, r[i] .* cos.(lam_i) .* sin(th_i[k]))
            append!(yy, r[i] .* sin.(lam_i) .* sin(th_i[k]))
            append!(zz, fill(r[i] * cos(th_i[k]), Nlam))
        end
    end
    U = real.(Vxx); V = real.(Vyy); W = real.(Vzz)
    mags = sqrt.(U .^ 2 .+ V .^ 2 .+ W .^ 2)
    return MStruct(x = xx, y = yy, z = zz, u = U, v = V, w = W, scale = scale,
                   options = argin, color = color, mags = mags)
end

function _ballfun_quiver_color_token(arg)
    if _isstr(arg)
        s = _mstr(arg)
        return !isempty(s) && all(c -> haskey(_MATLAB_COLORCHARS, c), s)
    elseif _ballfun_isnum(arg)
        # MATLAB's ismember compares numeric inputs with the character codes.
        return !isempty(arg) && all(x -> any(c -> x == Int(c), keys(_MATLAB_COLORCHARS)), arg)
    end
    return false
end

"""    quiver3Data(v::BallFunv, ...): `quiverData(v, ...)` (port of @ballfunv/quiver3.m)."""
quiver3Data(F::BallFunv, varargin...) = quiverData(F, varargin...)
