# Further MATLAB graphics built-ins used by the plotting methods of the 2D/3D
# and linop classes (quiver, contour, slice, spy, line, rectangle, stem3,
# scatter3, isosurface), emulated as in graphics.jl.

_GPROPS["quiver"] = ["XData", "YData", "ZData", "UData", "VData", "WData", "Color",
                     "LineStyle", "LineWidth", "Marker", "MarkerSize", "MarkerFaceColor",
                     "MarkerEdgeColor", "Clipping", "AutoScale",
                     "AutoScaleFactor", "MaxHeadSize", "ShowArrowHead", "DisplayName",
                     "Visible", "HandleVisibility", "Tag", "Parent"]
_GPROPS["rectangle"] = ["Position", "LineWidth", "LineStyle", "EdgeColor", "FaceColor",
                        "Curvature", "Visible", "HandleVisibility", "Tag", "Parent"]
_GPROPS["stem"] = ["XData", "YData", "ZData", "Color", "LineStyle", "LineWidth", "Marker",
                   "MarkerSize", "MarkerFaceColor", "MarkerEdgeColor", "BaseValue",
                   "DisplayName", "Visible", "HandleVisibility", "Tag", "Parent"]
_GPROPS["isosurface"] = ["XData", "YData", "ZData", "VData", "IsoValue", "FaceColor",
                         "EdgeColor", "Visible", "HandleVisibility", "Tag", "Parent"]
_GPROPS["scatter"] = ["XData", "YData", "ZData", "CData", "SizeData", "Marker",
                      "MarkerFaceColor", "MarkerEdgeColor", "Visible", "HandleVisibility",
                      "Tag", "Parent"]

function _quiver_linespec(s)
    _isstr(s) || return nothing
    spec = replace(lowercase(strip(_mstr(s))),
                   "square" => "s", "diamond" => "d",
                   "pentagram" => "p", "hexagram" => "h",
                   (name => code for (name, code) in _MATLAB_COLORNAMES)...)
    return _parseLineSpec(spec)
end

# MATLAB quiver(x, y, u, v[, LineSpec], ...) / quiver3(x, y, z, u, v, w, ...):
# one "quiver" object (MATLAB's automatic scaling is applied when drawing,
# see _quiver_scaled).
function _mquiver!(ax::ChebAxes, args...; dim3::Bool = false, scale = nothing)
    args = collect(Any, args)
    nnum = dim3 ? 6 : 4
    nums = [_mreal(_numarr(a)) for a in args[1:nnum]]
    rest = args[nnum+1:end]
    # The standalone flag may precede or follow the LineSpec. Once the
    # name-value pairs begin, "filled" can be an ordinary property value.
    filled = !isempty(rest) && _mstrcmpi(rest[1], "filled")
    filled && popfirst!(rest)
    spec = nothing
    if !isempty(rest) && _isstr(rest[1])
        sp = _quiver_linespec(rest[1])
        if sp !== nothing
            spec = sp
            popfirst!(rest)
            if !filled && !isempty(rest) && _mstrcmpi(rest[1], "filled")
                filled = true
                popfirst!(rest)
            end
        end
    end
    if scale !== nothing && isodd(length(rest))
        cheb_error("MATLAB:quiver:UnevenPvPairsCount", "Uneven parameter-value pairs.")
    end
    _newplot!(ax)
    ls, mk, col = spec === nothing ? (nothing, nothing, nothing) : spec
    ci = ax.props.ColorOrderIndex
    nco = size(_MATLAB_COLORORDER, 1)
    color = col === nothing ? _MATLAB_COLORORDER[mod(ci - 1, nco) + 1, :] : col
    ax.props.ColorOrderIndex = ci + 1
    h = _gobject("quiver"; XData = nums[1], YData = nums[2],
                 ZData = dim3 ? nums[3] : Float64[], UData = nums[dim3 ? 4 : 3],
                 VData = nums[dim3 ? 5 : 4], WData = dim3 ? nums[6] : Float64[],
                 Color = color, LineStyle = ls === nothing ? "-" : ls, LineWidth = 0.5,
                 Marker = mk === nothing || mk == "." ? "none" : mk,
                 MarkerSize = 6.0, MarkerFaceColor = filled ? "auto" : "none",
                 MarkerEdgeColor = "auto",
                 Clipping = "on", AutoScale = "on",
                 AutoScaleFactor = 0.9, MaxHeadSize = 0.2,
                 ShowArrowHead = mk === nothing ? "on" : "off",
                 DisplayName = "", Visible = "on", HandleVisibility = "on",
                 _Quiver3D = dim3,
                 _ColorIndex = col === nothing ? ci : 0)
    isempty(rest) || _mset!(h, rest...)
    if scale !== nothing
        h.AutoScale = scale > 0 ? "on" : "off"
        h.AutoScaleFactor = scale > 0 ? Float64(scale) : 0.9
    end
    _addchildren!(ax, [h])
    dim3 && ax.props.NextPlot == "replace" && (ax.props.View = [-37.5, 30.0])
    return h
end

# AutoScale uses the lengths of the coordinate spans in units of grid spacing.
function _quiver_scaled(h::MStruct)
    x = vec(h.XData); y = vec(h.YData); u = vec(h.UData); v = vec(h.VData)
    dim3 = !isempty(h.ZData)
    z = dim3 ? vec(h.ZData) : Float64[]
    w = dim3 ? vec(h.WData) : Float64[]
    if h.AutoScale == "on" && !isempty(u)
        n = sqrt(length(x))
        if dim3
            # quiver3 uses sqrt(N) for vector positions and the column/row
            # counts for gridded positions (observed via MATLAB ScaleFactor).
            rows, cols = if _misvector(h.XData)
                n, n
            else
                size(h.XData, 1), length(x) ÷ size(h.XData, 1)
            end
            del = hypot(_quiver_span(x) / cols, _quiver_span(y) / rows,
                        _quiver_span(z) / cols)
            len = mmaximum(_quiver_magnitudes(u, v, w))
            s = h.AutoScaleFactor * (del > 0 && len > 0 ? del / len : 1.0)
        else
            delx = (maximum(x) - minimum(x)) / n
            dely = (maximum(y) - minimum(y)) / n
            del = delx^2 + dely^2
            s = h.AutoScaleFactor
            if del > 0
                len = maximum(filter(isfinite, sqrt.((u .^ 2 .+ v .^ 2) ./ del));
                              init = 0.0)
                s = len > 0 ? s / len : 1.0
            end
        end
        u = u .* s; v = v .* s
        dim3 && (w = w .* s)
    end
    return x, y, z, u, v, w
end

_quiver_magnitudes(u, v, w) = msqrt.(u .^ 2 .+ v .^ 2 .+ w .^ 2)

function _quiver_span(arrays...)
    lo, hi = Inf, -Inf
    for a in arrays, v in a
        isfinite(v) || continue
        lo = min(lo, v)
        hi = max(hi, v)
    end
    return lo <= hi ? hi - lo : 0.0
end

# MATLAB contour / contourf / contour3 (X, Y, Z[, n or levels][, LineSpec],
# ...): one "contour" object.  (Automatic levels: about 10 "nice" values.)
function _mcontour!(ax::ChebAxes, kind::AbstractString, X, Y, Z, args...)
    args = collect(Any, args)
    levels = nothing
    nlev = nothing
    if !isempty(args) && _isnumarg(args[1])
        a = args[1]
        if a isa Number || length(a) == 1
            count = a isa Number ? a : only(a)
            count >= 0 || cheb_error("MATLAB:contour:NMustNotBeNegative",
                                     "Number of contour levels must not be negative.")
            nlev = trunc(Int, count)
        elseif !isempty(a)
            levels = Float64.(vec(collect(a)))
        end
        args = args[2:end]
    end
    spec = nothing
    if !isempty(args) && _isstr(args[1])
        sp = _parseLineSpec(args[1])
        if sp !== nothing
            spec = sp
            args = args[2:end]
        end
    end
    _newplot!(ax)
    Zr = _mreal(_numarr(Z))
    h = _gobject("contour"; XData = _mreal(_numarr(X)), YData = _mreal(_numarr(Y)),
                 ZData = Zr, LevelList = levels, LevelStep = nothing,
                 LineStyle = (spec === nothing || spec[1] === nothing) ? "-" : spec[1],
                 LineWidth = 0.5,
                 LineColor = (spec === nothing || spec[3] === nothing) ? "flat" : spec[3],
                 ZLocation = kind == "contour3" ? "data" : "zmin",
                 Fill = kind == "contourf" ? "on" : "off", ShowText = "off", DisplayName = "",
                 Visible = "on", HandleVisibility = "on")
    isempty(args) || _mset!(h, args...)
    zf = filter(isfinite, vec(h.ZData))
    zmin, zmax = isempty(zf) ? (0.0, 0.0) : extrema(zf)
    if h.LevelStep === nothing
        h.LevelStep = _mcontour_autostep(zmin, zmax)
    else
        h.LevelStep isa Real && h.LevelStep >= 0 ||
            cheb_error("MATLAB:contour:DataMustBeNonNegative", "LevelStep must be nonnegative.")
        h.LevelStep = Float64(h.LevelStep)
    end
    h._AutoLevels = h.LevelList === nothing && nlev === nothing
    if h.LevelList === nothing
        if zmax <= zmin
            h.LevelList = Float64[]
        elseif nlev === nothing
            h.LevelList = _mcontour_steplevels(zmin, zmax, h.LevelStep)
        else
            h.LevelList = linspace(zmin, zmax, nlev + 2)[2:end-1]
        end
        if kind == "contourf" && !isempty(h.LevelList) && first(h.LevelList) > zmin
            pushfirst!(h.LevelList, zmin)
        end
    end
    h.LevelList = sort!(unique!(Float64.(vec([h.LevelList;]))))
    _addchildren!(ax, [h])
    kind == "contour3" && ax.props.NextPlot == "replace" && (ax.props.View = [-37.5, 30.0])
    return h
end

function _mcontour_autostep(zmin, zmax)
    zmax > zmin || return 0.0
    # R2025a switches at 1.2, 2.4 and 6 in the decade of the data span.
    # Normalizing the span first preserves the transition at floating-point
    # boundaries, e.g. 0.6 / 0.1 is below 6, but nextfloat(0.6) / 0.1 is not.
    span = zmax - zmin
    decade = floor(log10(min(span, floatmax(Float64))))
    p = max(mpower(10.0, decade), nextfloat(0.0))
    scaled = isfinite(span) ? span / p : zmax / p - zmin / p
    step = max(mpower(10.0, decade - 1), nextfloat(0.0))
    return scaled < 1.2 ? step : scaled < 2.4 ? 2step : scaled < 6 ? 5step : p
end

function _mcontour_outputs!(ax::ChebAxes, h::MStruct, nargout::Int)
    ax.output = nargout == 2 ? (_mcontour_matrix(h), h) : (h,)
    return nargout == 2 ? ax.output : ax
end

function _mcontour_steplevels(zmin, zmax, step)
    isfinite(step) && step > 0 || return Float64[]
    lo, hi = zmin / step, zmax / step
    # The automatic list retains zero when the field extends below it,
    # and retains the upper endpoint when it lies on the contour grid.
    first = lo < 0 ? ceil(lo - 2eps(lo)) : floor(lo + 2eps(lo)) + 1
    last = floor(hi + 2eps(hi))
    levels = [k * step for k in first:last]
    isempty(levels) && return levels
    # Rounding a grid-aligned extremum away from the data can create a lower
    # endpoint curve or suppress an upper one. MATLAB uses the sampled endpoint.
    abs(levels[1] - zmin) <= 4eps(zmin) && (levels[1] = zmin)
    abs(levels[end] - zmax) <= 4eps(zmax) && (levels[end] = zmax)
    return levels
end

# Trace contours in grid-index coordinates and interpolate the mapped X and
# Y on the crossed edges. The contour matrix stores Cartesian coordinates.
function _mcontour_matrix(h::MStruct)
    X, Y, Z = h.XData, h.YData, _pmat(h.ZData)
    m, n = size(Z)
    C = _chebfun2_contourc(Z, h.LevelList)
    isempty(C) && return C
    collapsed = _mcontour_collapsed_vertices(X, Y, Z)
    curves = Matrix{Float64}[]
    endpoints = Tuple{Bool,Bool}[]
    spherefill = getfield_default(h, :_FromSphereFun, false)

    function oncollapsedvertex(p, level)
        j, i = C[1, p], C[2, p]
        isinteger(i) && isinteger(j) || return false
        v = CartesianIndex(Int(i), Int(j))
        return v in collapsed && Z[v] == level
    end

    k = 1
    while k <= size(C, 2)
        next = k + Int(C[2, k]) + 1
        if spherefill
            _mcontour_highleft!(view(C, :, k+1:next-1), Z)
        end
        isopen = !isempty(collapsed) && view(C, :, k+1) != view(C, :, next-1)
        ends = (isopen && oncollapsedvertex(k+1, C[1, k]),
                isopen && oncollapsedvertex(next-1, C[1, k]))
        for p in k+1:next-1
            j = min(floor(Int, C[1, p]), n - 1)
            i = min(floor(Int, C[2, p]), m - 1)
            u, v = C[1, p] - j, C[2, p] - i
            C[1, p] = _mcontour_coord(X, i, j, u, v, 2)
            C[2, p] = _mcontour_coord(Y, i, j, u, v, 1)
        end
        if !isempty(collapsed)
            _mcontour_append!(curves, endpoints, C[:, k:next-1], ends)
        end
        k = next
    end
    return isempty(collapsed) ? C : reduce(hcat, curves)
end

# R2025a's filled contours follow the boundary with high values on the
# left. Orient the trace on its sampling grid before mapping coordinates.
function _mcontour_highleft!(curve, Z)
    m, n = size(Z)
    for k in 1:size(curve, 2)-1
        x, y = curve[:, k]
        dx, dy = curve[:, k+1] .- (x, y)
        dx == dy == 0 && continue
        col, row = x + dx / 2, y + dy / 2
        # At a grid edge, either adjacent cell can give the gradient.
        for j in max(1, ceil(Int, col) - 1):min(n - 1, floor(Int, col)),
            i in max(1, ceil(Int, row) - 1):min(m - 1, floor(Int, row))
            a, b, c, d = Z[i, j], Z[i, j+1], Z[i+1, j], Z[i+1, j+1]
            u, v = col - j, row - i
            gx = (1 - v) * (b - a) + v * (d - c)
            gy = (1 - u) * (c - a) + u * (d - b)
            side = dx * gy - dy * gx
            isfinite(side) && !iszero(side) || continue
            side < 0 && reverse!(curve; dims = 2)
            return curve
        end
    end
    return curve
end

# A mapped boundary edge may collapse to a single point at a contour level,
# for example at the disk pole. The traces ending on that edge meet there.
function _mcontour_collapsed_vertices(X, Y, Z)
    vertices = Set{CartesianIndex{2}}()
    size(X) == size(Y) == size(Z) || return vertices
    m, n = size(Z)
    edges = (CartesianIndex.(1, 1:n), CartesianIndex.(m, 1:n),
             CartesianIndex.(1:m, 1), CartesianIndex.(1:m, n))
    for edge in edges, (a, b) in zip(edge, Iterators.drop(edge, 1))
        if X[a] == X[b] && Y[a] == Y[b] && Z[a] == Z[b]
            push!(vertices, a, b)
        end
    end
    return vertices
end

function _mcontour_append!(curves, endpoints, curve, ends)
    level = curve[1, 1]
    for i in reverse(eachindex(curves))
        any(ends) || break
        previous = curves[i]
        previous[1, 1] == level || break
        for a in 1:2, b in 1:2
            endpoints[i][a] && ends[b] || continue
            pa = a == 1 ? 2 : size(previous, 2)
            pb = b == 1 ? 2 : size(curve, 2)
            view(previous, :, pa) == view(curve, :, pb) || continue
            left = a == 1 ? view(previous, :, size(previous, 2):-1:2) : view(previous, :, 2:size(previous, 2))
            right = b == 1 ? view(curve, :, 3:size(curve, 2)) : view(curve, :, size(curve, 2)-1:-1:2)
            joined = hcat([level, size(left, 2) + size(right, 2)], left, right)
            remaining = (endpoints[i][3-a], ends[3-b])
            deleteat!(curves, i)
            deleteat!(endpoints, i)
            return _mcontour_append!(curves, endpoints, joined, remaining)
        end
    end
    push!(curves, curve)
    push!(endpoints, ends)
    return nothing
end

function _mcontour_coord(A, i, j, u, v, dim)
    if _misvector(A)
        k, t = dim == 1 ? (i, v) : (j, u)
        return A[k] + t * (A[k + 1] - A[k])
    end
    if v == 0 || v == 1
        i += Int(v)
        return A[i, j] + u * (A[i, j + 1] - A[i, j])
    end
    j += Int(u)
    return A[i, j] + v * (A[i + 1, j] - A[i, j])
end

# MATLAB slice(X, Y, Z, V, xs, ys, zs) for meshgrid data: one surface per
# slice plane, the values linearly interpolated between the grid planes.
function _mslice!(ax::ChebAxes, X, Y, Z, V, xs, ys, zs)
    x = X[1, :, 1]; y = Y[:, 1, 1]; z = Z[1, 1, :]
    hs = MStruct[]
    wasHold = ishold(ax)
    _newplot!(ax)
    hold(ax, true)
    function interp(g, s)
        j = clamp(searchsortedlast(g, s), 1, length(g) - 1)
        return j, (s - g[j]) / (g[j+1] - g[j])
    end
    for s in Float64.(vec([xs;]))
        j, t = interp(x, s)
        C = (1 - t) .* V[:, j, :] .+ t .* V[:, j+1, :]
        push!(hs, _msurface!(ax, "surf", fill(s, size(C)), Y[:, j, :], Z[:, j, :], C))
    end
    for s in Float64.(vec([ys;]))
        i, t = interp(y, s)
        C = (1 - t) .* V[i, :, :] .+ t .* V[i+1, :, :]
        push!(hs, _msurface!(ax, "surf", X[i, :, :], fill(s, size(C)), Z[i, :, :], C))
    end
    for s in Float64.(vec([zs;]))
        k, t = interp(z, s)
        C = (1 - t) .* V[:, :, k] .+ t .* V[:, :, k+1]
        push!(hs, _msurface!(ax, "surf", X[:, :, k], Y[:, :, k], fill(s, size(C)), C))
    end
    hold(ax, wasHold)
    ax.props.View = [-37.5, 30.0]
    ax.props.XGrid = ax.props.YGrid = ax.props.ZGrid = "on"
    return hs
end

# MATLAB spy(S[, LineSpec[, markersize]]): the nonzero pattern of a matrix.
# (MATLAB's default marker size depends on the figure size; 6 is used.)
function _mspy!(ax::ChebAxes, S, args...)
    S = _numarr(S)
    m, n = size(S)
    idx = findall(!iszero, S)
    i = Float64[c[1] for c in idx]
    j = Float64[c[2] for c in idx]
    spec = (!isempty(args) && _isstr(args[1])) ? _mstr(args[1]) : "."
    ms = (length(args) >= 2 && args[2] isa Real) ? args[2] :
         ((length(args) >= 1 && args[1] isa Real) ? args[1] : 6)
    hs = _mplot!(ax, j, i, spec, "markersize", ms)
    _axset!(ax, "XLim", [0, n + 1], "YLim", [0, m + 1], "YDir", "reverse",
            "PlotBoxAspectRatio", [n + 1, m + 1, 1])
    _mxlabel!(ax, "nz = $(length(idx))")
    return hs
end

# MATLAB line(X, Y, name, value, ...): lines (one per column), no NEWPLOT.
function _mline!(ax::ChebAxes, X, Y, args...)
    np = ax.props.NextPlot
    ax.props.NextPlot = "add"
    hs = _mplot!(ax, X, Y, args...)
    ax.props.NextPlot = np
    return hs
end

# MATLAB rectangle('Position', [x y w h], ...).
function _mrectangle!(ax::ChebAxes, args...)
    h = _gobject("rectangle"; Position = [0.0, 0.0, 1.0, 1.0], LineWidth = 0.5,
                 LineStyle = "-", EdgeColor = [0.0, 0.0, 0.0], FaceColor = "none",
                 Curvature = [0.0, 0.0], Visible = "on", HandleVisibility = "on")
    _mset!(h, args...)
    _newplot!(ax)
    _addchildren!(ax, [h])
    return h
end

# MATLAB stem3(X, Y, Z[, 'fill'], name, value, ...).
function _mstem3!(ax::ChebAxes, X, Y, Z, args...)
    args = collect(Any, args)
    filled = !isempty(args) && _mstrcmpi(args[1], "fill")
    filled && (args = args[2:end])
    _newplot!(ax)
    ci = ax.props.ColorOrderIndex
    nco = size(_MATLAB_COLORORDER, 1)
    color = _MATLAB_COLORORDER[mod(ci - 1, nco) + 1, :]
    ax.props.ColorOrderIndex = ci + 1
    h = _gobject("stem"; XData = _numarr(X), YData = _numarr(Y), ZData = _numarr(Z),
                 Color = color, LineStyle = "-", LineWidth = 0.5, Marker = "o",
                 MarkerSize = 6.0, MarkerFaceColor = filled ? color : "none",
                 MarkerEdgeColor = "auto", BaseValue = 0.0, DisplayName = "",
                 Visible = "on", HandleVisibility = "on", _ColorIndex = ci)
    isempty(args) || _mset!(h, args...)
    _addchildren!(ax, [h])
    ax.props.NextPlot == "replace" && (ax.props.View = [-37.5, 30.0])
    ax.props.XGrid = ax.props.YGrid = ax.props.ZGrid = "on"
    return h
end

# MATLAB scatter3(x, y, z, [], c): markers coloured by c.
function _mscatter3!(ax::ChebAxes, x, y, z, c)
    _newplot!(ax)
    h = _gobject("scatter"; XData = Float64.(vec(x)), YData = Float64.(vec(y)),
                 ZData = Float64.(vec(z)), CData = Float64.(vec(c)), SizeData = 36.0,
                 Marker = "o", MarkerFaceColor = "none", MarkerEdgeColor = "flat",
                 Visible = "on", HandleVisibility = "on")
    _addchildren!(ax, [h])
    ax.props.NextPlot == "replace" && (ax.props.View = [-37.5, 30.0])
    return h
end

# MATLAB patch(isosurface(X, Y, Z, V, isovalue)): recorded as an "isosurface"
# object holding the volume data and the level (the triangulation is not
# computed here).
function _misosurface!(ax::ChebAxes, X, Y, Z, V, isoval)
    _newplot!(ax)
    h = _gobject("isosurface"; XData = X, YData = Y, ZData = Z, VData = V,
                 IsoValue = Float64(isoval), FaceColor = "flat", EdgeColor = "none",
                 Visible = "on", HandleVisibility = "on")
    _addchildren!(ax, [h])
    return h
end
