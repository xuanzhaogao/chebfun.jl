# Plot data of SPHEREFUN objects: the data parts of @spherefun/plot.m,
# surf.m, contour.m, contour3.m and plotcoeffs2.m (the graphics belong to the
# plotting component).  These functions return MStructs with the arrays
# MATLAB would pass to its plotting commands.

# MATLAB rescale(A, l, u, 'InputMin', inmin, 'InputMax', inmax) (from its
# documented definition).
function _spherefun_rescale(A, l, u; inmin = nothing, inmax = nothing)
    inmin = inmin === nothing ? minimum(A) : inmin
    inmax = inmax === nothing ? maximum(A) : inmax
    if inmax == inmin
        return l .+ 0 .* A
    end
    return l .+ ((A .- inmin) ./ (inmax - inmin)) .* (u - l)
end

"""
    data = surfData(f::SphereFun, ...)
    data = surfData(f, "numpts", n)
    data = surfData(f, "grid")  /  surfData(f, "grid", linespec)
    data = surfData(f, "projection", type)

Data of SURF(F) for a SPHEREFUN (port of the data part of
@spherefun/surf.m): an MStruct with the surface `x`, `y`, `z` (the unit
sphere, a "bumpy" sphere with radius 1 + rescaled f, or a map projection:
"equirectangular", "hammer", "albers", "eckert2", "winkel3", "mercator",
"sinusoidal"), the colours `C` (f on an n x n (default 200) grid in
(lambda, theta)), the plotting `options`, the axis limits `lim` (sphere
plots) and, with "grid", the grid lines `gridLam` and `gridTh` (each an
MStruct with coordinates `x`, `y`, `z`).
"""
function surfData(f::SphereFun, varargin...)
    if isempty(f)
        return MStruct(x = Float64[], y = Float64[], z = Float64[], C = Float64[], options = Any[])
    end
    nargin = 1 + length(varargin)

    # Number of points to plot
    minPlotNum = 200
    # Number of grid lines to plot (if asked)
    numGridPtsLam = 24
    numGridPtsTh = 12
    gridLineType = "k-"
    addGrid = false
    plotType = "sphere"
    defaultOpts = Any["facecolor", "interp", "edgealpha", 0.5, "edgecolor", "none"]

    args = Any[varargin...]
    argin = Any[]
    while !isempty(args)
        if _sa_streq(args[1], "numpts")
            minPlotNum = args[2]
            deleteat!(args, 1:2)
        elseif _sa_streq(args[1], "grid")
            addGrid = true
            # (MATLAB tests the parity of the original NARGIN.)
            if mod(nargin, 2) == 0
                gridLineType = "k-"
                deleteat!(args, 1)
            else
                gridLineType = args[2]
                deleteat!(args, 1:2)
            end
        elseif _sa_streq(args[1], "projection")
            plotType = String(args[2])
            if !(lowercase(plotType) in ("sphere", "bumpy"))
                addGrid = true
            end
            deleteat!(args, 1:2)
        else
            push!(argin, popfirst!(args))
        end
    end

    l = linspace(-pi, pi, minPlotNum)
    t = linspace(0, pi, minPlotNum)
    C = fevalm(f, l, t)
    ll, tt = _sa_meshgrid(l, t)

    # Make some corrections to C for prettier plotting.
    if mnorm(C .- C[1, 1], Inf) < 1e-10
        # If vals are very close up to round off then the color scale is
        # hugely distorted. This fixes that.
        n, m = size(C)
        C = C[1, 1] .* ones(n, m)
    end

    # Grid lines:
    llgl, ttgl = _sa_meshgrid(linspace(-pi, pi, numGridPtsLam + 1), linspace(0, pi, minPlotNum))
    llgt, ttgt = _sa_meshgrid(linspace(-pi, pi, minPlotNum), linspace(0, pi, numGridPtsTh + 1))

    if lowercase(plotType) in ("sphere", "bumpy")
        vv = ones(size(ll))
        lim = [-1.0, 1.0]
        if lowercase(plotType) == "bumpy"
            scl = 0.15
            vv = vv .+ _spherefun_rescale(C, -scl, scl) # Only bump out by scl.
            lim = lim .+ [-scl, scl]                    # Pad the axis limits.
        end
        xx, yy, zz = _spherefun_sph2cart(ll, pi / 2 .- tt, vv)
        data = MStruct(x = xx, y = yy, z = zz, C = C, options = vcat(defaultOpts, argin),
                       lim = lim, gridLineType = gridLineType)
        if addGrid
            xg, yg, zg = _spherefun_sph2cart(llgl, pi / 2 .- ttgl, 1 .+ 0 .* llgl)
            data.gridLam = MStruct(x = xg, y = yg, z = zg)
            xg, yg, zg = _spherefun_sph2cart(llgt, pi / 2 .- ttgt, 1 .+ 0 .* llgt)
            data.gridTh = MStruct(x = permutedims(xg), y = permutedims(yg), z = permutedims(zg))
        end
        return data
    else
        xh, yh = _spherefun_sph2map(plotType, ll, tt)
        data = MStruct(x = xh, y = yh, z = 0 .* xh, C = C, options = vcat(defaultOpts, argin),
                       gridLineType = gridLineType, projection = plotType)
        if addGrid
            xg, yg = _spherefun_sph2map(plotType, llgl, ttgl)
            data.gridLam = MStruct(x = xg, y = yg)
            xg, yg = _spherefun_sph2map(plotType, permutedims(llgt), permutedims(ttgt))
            data.gridTh = MStruct(x = xg, y = yg)
        end
        return data
    end
end

# Map projections of the sphere (lam: longitude, th: co-latitude).
function _spherefun_sph2map(type, lam, th)
    type = lowercase(String(type))
    if type == "equirectangular"
        xh = lam
        yh = th
    elseif type == "hammer"
        xh = 2 * sqrt(2) .* sin.(th) .* sin.(lam ./ 2) ./ sqrt.(1 .+ sin.(th) .* cos.(lam ./ 2))
        yh = sqrt(2) .* cos.(th) ./ sqrt.(1 .+ sin.(th) .* cos.(lam ./ 2))
    elseif type == "albers"
        # Parameters for projection
        th0 = pi / 2
        lam0 = 0
        th1 = pi / 2
        th2 = pi / 6
        n = 0.5 * (cos(th1) + cos(th2))
        phi = n .* (lam .- lam0)
        C = sin(th1)^2 + 2 * n * cos(th1)^2
        rho = sqrt.(C .- 2 * n .* cos.(th)) ./ n
        rho0 = sqrt(C - 2 * n * cos(th0)) / n
        xh = rho .* sin.(phi)
        yh = rho0 .- rho .* cos.(phi)
    elseif type == "eckert2"
        th = pi / 2 .- th
        xh = 2 .* lam .* sqrt.((4 .- 3 .* sin.(abs.(th))) ./ 6 .* pi)
        yh = sign.(th) .* (sqrt(2 * pi / 3) .* (2 .- sqrt.(4 .- 3 .* sin.(abs.(th)))))
    elseif type == "winkel3"
        th = pi / 2 .- th
        th1 = acos(2 / pi)
        sincalpha = _spherefun_mysinc(acos.(cos.(th) .* cos.(lam ./ 2)))
        xh = 0.5 .* (lam .* cos(th1) .+ 2 .* cos.(th) .* sin.(lam ./ 2) ./ sincalpha)
        yh = 0.5 .* (th .+ sin.(th) ./ sincalpha)
    elseif type == "mercator"
        th = pi / 2 .- th
        xh = lam
        yh = log.(tan.(pi / 4 .+ th ./ 2))
    elseif type == "sinusoidal"
        th = pi / 2 .- th
        xh = lam .* cos.(th)
        yh = th
    else
        xh = lam
        yh = th
    end
    return xh, yh
end

function _spherefun_mysinc(x)
    out = sin.(x) ./ x
    out[x .== 0] .= 1
    return out
end

"""
    data = plotData(f::SphereFun)                 (surface plot data)
    data = plotData(f, "zebra")
    data = plotData(f, S)                         (S a line spec: pivot plot)
    data = plotData(f, ...)                       (surface plot options)

Data of PLOT(F) for a SPHEREFUN (port of the data part of
@spherefun/plot.m).  With a line specification S (fewer than 5 characters):
the pivot locations on the sphere `pivots` (n x 3, doubled up: each pivot
and its image under (x, y, z) -> (-x, -y, z)), the marker, colour and line
style, and with a line style the circles through the pivots (`colCircs`,
`rowCircs`, k x 3 matrices with NaN separators).  Otherwise the surface
data (`surfData`).
"""
function plotData(f::SphereFun, varargin...)
    if isempty(varargin)
        if !isreal(f)
            return invoke(plotData, Tuple{SeparableApprox}, f)
        end
        return surfData(f)
    end
    s = varargin[1] isa Symbol ? String(varargin[1]) : varargin[1]
    if !(s isa AbstractString && length(s) < 5)
        if _sa_streq(s, "zebra")
            data = surfData(f)
            data.zebra = true
            return data
        else
            return surfData(f, varargin...)
        end
    end

    ## Column, row, pivot plot
    plot_full_grid = false
    dom = f.domain
    # Only option with <=3 letters is a colour, marker, line
    ll = [m.match for m in eachmatch(r"[-:.]+", s)]
    cc = [m.match for m in eachmatch(r"[bgrcmykw]", s)]       # color
    mm = [m.match for m in eachmatch(r"[.ox+*sdv^<>ph]", s)]  # marker
    if !isempty(ll)
        if lowercase(ll[1]) == "."
            # so we have . first. Don't plot a line.
            ll = String[]
        elseif lowercase(ll[1]) == ".-"
            # so we have . first. Don't plot a line.
            ll[1] = "-"
        end
    end
    plotline = !isempty(ll)  # plot row and col pivot lines?
    isempty(mm) && (mm = ["."])
    isempty(cc) && (cc = ["b"])

    n, m = length(f; nargout = 2)
    LL, TT = _sa_meshgrid(linspace(dom[1], dom[2], n + 1), linspace(dom[3], dom[4], div(m, 2) + 1))

    # Plot the pivots on the surface of the sphere.
    pivots = f.pivotLocations
    pivotsCart = zeros(size(pivots, 1), 3)
    if iscolat(f)
        pivotsCart[:, 1] = cos.(pivots[:, 1]) .* sin.(pivots[:, 2])
        pivotsCart[:, 2] = sin.(pivots[:, 1]) .* sin.(pivots[:, 2])
        pivotsCart[:, 3] = cos.(pivots[:, 2])
        XX = cos.(LL) .* sin.(TT)
        YY = sin.(LL) .* sin.(TT)
        ZZ = cos.(TT)
    else
        pivotsCart[:, 1] = cos.(pivots[:, 1]) .* cos.(pivots[:, 2])
        pivotsCart[:, 2] = sin.(pivots[:, 1]) .* cos.(pivots[:, 2])
        pivotsCart[:, 3] = sin.(pivots[:, 2])
        XX = cos.(LL) .* cos.(TT)
        YY = sin.(LL) .* cos.(TT)
        ZZ = sin.(TT)
    end
    # Also plot the points on the other side of the sphere.
    pivotsCart = [pivotsCart; [(-pivotsCart[:, 1:2]) pivotsCart[:, 3]]]

    data = MStruct(pivots = pivotsCart, marker = mm[1], color = cc[1],
                   lineStyle = plotline ? ll[1] : "none", markerSize = 7,
                   options = Any[varargin[2:end]...], lim = [-1.0, 1.0],
                   view = [180 - 37.5, 30])
    if plot_full_grid
        data.gridX = XX
        data.gridY = YY
        data.gridZ = ZZ
    end

    if plotline
        num_t = plot_full_grid ? max(50 * size(XX, 1), 201) : 201
        t = linspace(-pi, pi, num_t)  # Parametric variable
        colCircs = zeros(0, 3)
        rowCircs = zeros(0, 3)
        baseRowCirc = [cos.(t) sin.(t)]
        for k in 1:size(pivots, 1)
            if (abs(pivotsCart[k, 3] + 1) > 100 * eps()) && (abs(pivotsCart[k, 3] - 1) > 100 * eps())
                # Circle through the pivot and the poles:
                r = pivotsCart[k:k, 1:2] ./ sqrt(sum(pivotsCart[k, 1:2] .^ 2))
                colCircs = [colCircs; [sin.(t) * r cos.(t)]]
                colCircs = [colCircs; [NaN NaN NaN]]
                # Circle of latitude through the pivot:
                rowCircs = [rowCircs; [sin(pivots[k, 2]) .* baseRowCirc pivotsCart[k, 3] .* ones(num_t)]]
                rowCircs = [rowCircs; [NaN NaN NaN]]
            else # Pivot at the pole
                if !isempty(colCircs) # No circle through poles yet
                    colCircs = [colCircs; [sin.(t) * [1 0] cos.(t)]]
                    colCircs = [colCircs; [NaN NaN NaN]]
                end
            end
        end
        data.colCircs = colCircs
        data.rowCircs = rowCircs
    end
    return data
end

# Parse the arguments of contour/contour3 for a SPHEREFUN.
function _spherefun_contourArgs(varargin; pivots::Bool = true)
    minplotnum = 200
    doPivotPlot = false
    args = Any[varargin...]
    argin = Any[]
    while !isempty(args)
        if _sa_streq(args[1], "numpts")      # If given numpts then use them.
            minplotnum = args[2]
            deleteat!(args, 1:2)
        elseif pivots && _sa_streq(args[1], "pivots")
            doPivotPlot = true
            if length(args) < 2
                cheb_error("CHEBFUN:SPHEREFUN:contour:pivotStyle", "Pivot style undefined.")
            end
            push!(argin, args[2])
            deleteat!(args, 1:2)
        else
            push!(argin, popfirst!(args))
        end
    end
    return minplotnum, doPivotPlot, argin
end

# The contour lines (in (lambda, theta)) of the samples of f; levels from the
# first numeric argument (MATLAB contour(x, y, Z, n) or contour(x, y, Z, v)),
# otherwise 10 automatic levels.
function _spherefun_contourLines(f::SphereFun, minplotnum, argin)
    dom = f.domain
    x = linspace(dom[1], dom[2], minplotnum)
    y = linspace(dom[3], dom[4], minplotnum)
    vals = sample(f, minplotnum - 1, minplotnum)
    vals = [vals vals[:, 1]]
    positional = !isempty(argin) && _sa_isnumericarg(first(argin))
    levels = positional ? first(argin) : 10
    rest = positional ? argin[2:end] : argin
    # After the optional line specification, the remaining arguments are
    # name-value pairs. A LevelList property overrides the positional levels.
    start = !isempty(rest) && _isstr(first(rest)) &&
            _parseLineSpec(first(rest)) !== nothing ? 2 : 1
    for k in start:2:length(rest)-1
        if _sa_streq(rest[k], "levellist")
            levels = vec(collect(rest[k+1]))
            length(levels) == 1 && (levels = repeat(levels, 2))
        end
    end
    Cm = _chebfun2_contourc(x, y, vals, levels)
    return x, y, vals, Cm, rest
end

"""
    data = contourData(f::SphereFun, ...)
    data = contourData(f, n)  /  contourData(f, v)   (n levels / levels v)
    data = contourData(f, "numpts", n)
    data = contourData(f, "pivots", S)

Data of CONTOUR(F) for a SPHEREFUN (port of the data part of
@spherefun/contour.m): the sample grid `lam`, `th` and values `vals`, the
contour matrix `C` (in (lambda, theta)) and the contour lines on the unit
sphere `lines` (a vector of 3 x k matrices) with their `levels`; the
remaining plotting arguments `args`; with "pivots" the pivot plot data
(`plotData(f, S)`).
"""
function contourData(f::SphereFun, varargin...)
    if isempty(f)
        return MStruct(lam = Float64[], th = Float64[], vals = Float64[], lines = Matrix{Float64}[],
                       levels = Float64[], args = Any[])
    end
    minplotnum, doPivotPlot, argin = _spherefun_contourArgs(varargin)
    pivotData = nothing
    if doPivotPlot
        if !isempty(argin) && argin[1] isa AbstractString && length(argin[1]) < 5
            pivotData = plotData(f, argin[1])
            argin = argin[2:end]
        end
    end
    x, y, vals, Cm, rest = _spherefun_contourLines(f, minplotnum, argin)

    # Map the contour lines to the sphere:
    if iscolat(f)
        xc = (ll, tt) -> cos.(ll) .* sin.(tt)
        yc = (ll, tt) -> sin.(ll) .* sin.(tt)
        zc = tt -> cos.(tt)
    else
        xc = (ll, tt) -> cos.(ll) .* cos.(tt)
        yc = (ll, tt) -> sin.(ll) .* cos.(tt)
        zc = tt -> sin.(tt)
    end
    lines = Matrix{Float64}[]
    levels = Float64[]
    cl = size(Cm, 2)
    k = 1
    while k < cl
        kl = Int(Cm[2, k])
        v = k+1:k+kl
        push!(lines, permutedims([vec(xc(Cm[1, v], Cm[2, v])) vec(yc(Cm[1, v], Cm[2, v])) vec(zc(Cm[2, v]))]))
        push!(levels, Cm[1, k])
        k = k + kl + 1
    end
    return MStruct(lam = x, th = y, vals = vals, C = Cm, lines = lines, levels = levels,
                   args = rest, pivots = pivotData, lim = [-1.0, 1.0])
end

"""
    data = contour3Data(f::SphereFun, ...)

Data of CONTOUR3(F) for a SPHEREFUN (port of the data part of
@spherefun/contour3.m): as `contourData`, with the contour lines on a
"bumpy" sphere of radius 1 + 0.15 (rescaled level), and the axis limits.
"""
function contour3Data(f::SphereFun, varargin...)
    if isempty(f)
        return MStruct(lam = Float64[], th = Float64[], vals = Float64[], lines = Matrix{Float64}[],
                       levels = Float64[], args = Any[])
    end
    minplotnum, _, argin = _spherefun_contourArgs(varargin; pivots = false)
    x, y, vals, Cm, rest = _spherefun_contourLines(f, minplotnum, argin)

    if iscolat(f)
        xc = (ll, tt, rr) -> rr .* cos.(ll) .* sin.(tt)
        yc = (ll, tt, rr) -> rr .* sin.(ll) .* sin.(tt)
        zc = (tt, rr) -> rr .* cos.(tt)
    else
        xc = (ll, tt, rr) -> rr .* cos.(ll) .* cos.(tt)
        yc = (ll, tt, rr) -> rr .* sin.(ll) .* cos.(tt)
        zc = (tt, rr) -> rr .* sin.(tt)
    end

    scl = 0.15           # Match the bumpy parameter in SPHEREFUN/SURF().
    lim = [-1 - scl, 1 + scl] # Pad the axis limits.
    mM = minandmax2(f)

    lines = Matrix{Float64}[]
    levels = Float64[]
    cl = size(Cm, 2)
    k = 1
    while k < cl
        kl = Int(Cm[2, k])
        v = k+1:k+kl
        rr = _spherefun_rescale(Cm[1, k], 1 - scl, 1 + scl; inmin = mM[1], inmax = mM[2])
        push!(lines, permutedims([vec(xc(Cm[1, v], Cm[2, v], rr)) vec(yc(Cm[1, v], Cm[2, v], rr)) vec(zc(Cm[2, v], rr))]))
        push!(levels, Cm[1, k])
        k = k + kl + 1
    end
    return MStruct(lam = x, th = y, vals = vals, C = Cm, lines = lines, levels = levels,
                   args = rest, lim = lim)
end

"""
    data = plotcoeffs2Data(f::SphereFun)

Data of PLOTCOEFFS2(F) for a SPHEREFUN (port of the data part of
@spherefun/plotcoeffs2.m): the absolute values of the 2D Fourier
coefficients `z` on the grid of wave numbers `x` (rows) and `y` (columns).
"""
function plotcoeffs2Data(f::SphereFun)
    X = abs.(_sa_asmat(coeffs2(f))) # Absolute value of coefficients.
    m, n = size(X)
    wavem = collect(-cld(m - 1, 2):fld(m - 1, 2))
    waven = collect(-cld(n - 1, 2):fld(n - 1, 2))
    xx, yy = _sa_meshgrid(waven, wavem)
    return MStruct(x = xx, y = yy, z = X, zscale = "log")
end

"""
    data = quiverData(fx::SphereFun, fy::SphereFun, fz::SphereFun)

Data of QUIVER(FX, FY, FZ) for the tangent vector field with SPHEREFUN
components (port of the data part of @spherefun/quiver.m): the arrows at
the 2562 icosahedral nodes (`x`, `y`, `z`) with components `u`, `v`, `w`,
the arrow scaling `scale` (2), the colour and the background sphere that
MATLAB draws when the plot is not held (see `quiverData(::SphereFunv)`).
"""
function quiverData(fx::SphereFun, fy::SphereFun, fz::SphereFun)
    # Generate a unit sphere (plotted slightly smaller than the unit sphere).
    XX, YY, ZZ = _spherefunv_sphere(101)
    clr = [255, 255, 204] ./ 255
    scl = 0.99

    # Plot the vectors at the icosahedral nodes:
    x, _ = _spherefunv_getIcosNodes(4, 0)  # Gives 2562 nodes
    fxv = feval(fx, x[:, 1], x[:, 2], x[:, 3])
    fyv = feval(fy, x[:, 1], x[:, 2], x[:, 3])
    fzv = feval(fz, x[:, 1], x[:, 2], x[:, 3])

    return MStruct(x = x[:, 1], y = x[:, 2], z = x[:, 3], u = fxv, v = fyv, w = fzv, scale = 2,
                   color = "k", sphereX = scl .* XX, sphereY = scl .* YY, sphereZ = scl .* ZZ,
                   sphereColor = clr, lim = [-1.0, 1.0, -1.0, 1.0, -1.0, 1.0])
end
