# A minimal emulation of the MATLAB graphics functions that the Chebfun
# plotting code calls (plot, plot3, set, get, hold, xlim, surf, mesh, fill,
# text, annotation, shading, ...).  MATLAB's graphics are built-ins, so this is
# written from the MATLAB documentation and checked against MATLAB R2025a
# outputs; it records the graphics objects in a `ChebAxes` (see types.jl)
# instead of drawing them.

# ------------------------------------------------------------ constants -----

# MATLAB R2025a default axes ColorOrder (get(groot, 'DefaultAxesColorOrder')).
const _MATLAB_COLORORDER = [0.066 0.443 0.745; 0.866 0.329 0.0; 0.929 0.694 0.125;
                            0.521 0.086 0.819; 0.231 0.666 0.196; 0.184 0.745 0.937;
                            0.819 0.015 0.545]

# Default edge colour of surfaces (R2025a).
const _MATLAB_SURF_EDGECOLOR = [33.0, 33.0, 33.0] ./ 255

const _MATLAB_COLORCHARS = Dict('r' => [1.0, 0.0, 0.0], 'g' => [0.0, 1.0, 0.0],
                                'b' => [0.0, 0.0, 1.0], 'c' => [0.0, 1.0, 1.0],
                                'm' => [1.0, 0.0, 1.0], 'y' => [1.0, 1.0, 0.0],
                                'k' => [0.0, 0.0, 0.0], 'w' => [1.0, 1.0, 1.0])
const _MATLAB_COLORNAMES = Dict("red" => 'r', "green" => 'g', "blue" => 'b',
                                "cyan" => 'c', "magenta" => 'm', "yellow" => 'y',
                                "black" => 'k', "white" => 'w')

# Marker abbreviations and their canonical MATLAB names (get(h, 'Marker')).
const _MATLAB_MARKERS = Dict("o" => "o", "+" => "+", "*" => "*", "." => ".",
                             "x" => "x", "_" => "_", "|" => "|", "^" => "^",
                             "v" => "v", ">" => ">", "<" => "<", "none" => "none",
                             "s" => "square", "square" => "square",
                             "d" => "diamond", "diamond" => "diamond",
                             "p" => "pentagram", "pentagram" => "pentagram",
                             "h" => "hexagram", "hexagram" => "hexagram")

const _MATLAB_LINESTYLES = ("-", "--", ":", "-.", "none")

# Property names of the graphics objects (for MATLAB's case-insensitive,
# unambiguous-prefix property name matching).
const _GPROPS = Dict(
    "animatedline" => ["Color", "LineStyle", "LineWidth", "Marker", "MarkerSize",
                       "MarkerEdgeColor", "MarkerFaceColor", "XData", "YData", "ZData",
                       "DisplayName", "Visible", "HandleVisibility", "Tag", "Parent"],
    "line" => ["Color", "LineStyle", "LineWidth", "Marker", "MarkerSize",
               "MarkerEdgeColor", "MarkerFaceColor", "MarkerIndices", "XData",
               "YData", "ZData", "DisplayName", "Visible", "HandleVisibility",
               "Tag", "UserData", "LineJoin", "Clipping", "SeriesIndex",
               "AlignVertexCenters", "Parent"],
    "surface" => ["XData", "YData", "ZData", "CData", "FaceColor", "EdgeColor",
                  "FaceAlpha", "EdgeAlpha", "LineStyle", "LineWidth", "Marker",
                  "MarkerSize", "MarkerEdgeColor", "MarkerFaceColor", "MeshStyle",
                  "FaceLighting", "EdgeLighting", "DisplayName", "Visible",
                  "HandleVisibility", "Tag", "UserData", "AlphaData",
                  "AlphaDataMapping", "CDataMapping", "Parent"],
    "patch" => ["XData", "YData", "ZData", "CData", "FaceColor", "EdgeColor",
                "FaceAlpha", "EdgeAlpha", "LineStyle", "LineWidth", "Marker",
                "MarkerSize", "DisplayName", "Visible", "HandleVisibility", "Tag",
                "UserData", "Parent"],
    "contour" => ["XData", "YData", "ZData", "LevelList", "LevelStep", "LineStyle", "LineWidth",
                  "LineColor", "ZLocation", "Fill", "ShowText", "DisplayName", "Visible",
                  "HandleVisibility", "Tag", "Parent"],
    "text" => ["Position", "String", "FontSize", "FontName", "FontWeight",
               "HorizontalAlignment", "VerticalAlignment", "Rotation", "Color",
               "Interpreter", "Visible", "HandleVisibility", "Tag", "Parent"],
    "arrowshape" => ["Position", "X", "Y", "HeadLength", "HeadWidth", "HeadStyle",
                     "Color", "LineStyle", "LineWidth", "Visible", "Units", "Parent",
                     "Tag"],
)

# ---------------------------------------------------------- small helpers ---

_mstr(x::AbstractString) = String(x)
_mstr(x::Symbol) = String(x)
_mstr(x::Char) = string(x)
_mstr(x) = x
_isstr(x) = x isa AbstractString || x isa Symbol || x isa Char
_isnumarg(x) = x isa Number || (x isa AbstractArray && (isempty(x) || eltype(x) <: Number))
_mstrcmpi(a, b::AbstractString) = _isstr(a) && lowercase(_mstr(a)) == lowercase(b)

# A numeric argument as a Float64 (or ComplexF64) array.
_numarr(x::Number) = fill(float(x), 1, 1)
_numarr(x::AbstractArray) = isempty(x) ? zeros(0, 0) : float.(collect(x))
# MATLAB isvector (including scalars).
_misvector(x::AbstractVector) = true
_misvector(x::AbstractMatrix) = size(x, 1) == 1 || size(x, 2) == 1
_misvector(x) = false
_mreal(x) = real.(x)
_isrgbdata(x) = x isa AbstractArray{<:Real,3} && size(x, 3) == 3

"""Graphics object (MStruct) of type `kind` with the given properties."""
_gobject(kind::AbstractString; kw...) = MStruct(:Type => String(kind), kw...)

# ------------------------------------------------------------------ axes -----

function _axdefaults()
    return MStruct(XLim = [0.0, 1.0], YLim = [0.0, 1.0], ZLim = [0.0, 1.0],
                   XLimMode = "auto", YLimMode = "auto", ZLimMode = "auto",
                   XScale = "linear", YScale = "linear", ZScale = "linear",
                   XDir = "normal", YDir = "normal", ZDir = "normal",
                   XTick = nothing, YTick = nothing, ZTick = nothing,
                   Title = "", XLabel = "", YLabel = "", ZLabel = "",
                   XGrid = "off", YGrid = "off", ZGrid = "off",
                   NextPlot = "replace", ColorOrderIndex = 1,
                   View = [0.0, 90.0], Visible = "on",
                   DataAspectRatio = [1.0, 1.0, 1.0], DataAspectRatioMode = "auto",
                   PlotBoxAspectRatio = [1.0, 0.7887, 0.7887],
                   PlotBoxAspectRatioMode = "auto",
                   CLim = [0.0, 1.0], CLimMode = "auto", Colormap = "parula",
                   Legend = nothing, _COIManual = false)
end

ChebAxes() = ChebAxes(MStruct[], _axdefaults(), nothing)

function Base.show(io::IO, ax::ChebAxes)
    types = [h.Type for h in ax.children]
    print(io, "ChebAxes with ", length(ax.children), " graphics object",
          length(ax.children) == 1 ? "" : "s")
    isempty(types) || print(io, " (", join(unique(types), ", "), ")")
end

"""
    hold(ax::ChebAxes, state=true)

MATLAB `hold on` (`state = true` or `"on"`) / `hold off` for a `ChebAxes`:
with hold on, later plotting calls on `ax` add to its children instead of
replacing them.  Returns `ax`.
"""
function hold(ax::ChebAxes, state = true)
    on = state isa Bool ? state : _mstrcmpi(state, "on")
    ax.props.NextPlot = on ? "add" : "replace"
    return ax
end

"""`ishold(ax)`: true if `hold` is on for the `ChebAxes` `ax`."""
ishold(ax::ChebAxes) = ax.props.NextPlot == "add"

# MATLAB newplot: with hold off, clear the axes (`cla reset`).
function _newplot!(ax::ChebAxes)
    if ax.props.NextPlot == "replace"
        empty!(ax.children)
        coiManual = ax.props._COIManual
        ax.props = _axdefaults()
        ax.props._COIManual = coiManual
    end
    return ax
end

# MATLAB set(gca, 'ColorOrderIndex', k).  (MATLAB R2025a: once the index has
# been set explicitly, lines whose colour is given in a LineSpec no longer
# advance it; this state survives NEWPLOT.  The emulation follows what is
# observed in MATLAB for the Chebfun plotting functions.)
function _setCOI!(ax::ChebAxes, k::Integer)
    ax.props.ColorOrderIndex = Int(k)
    ax.props._COIManual = true
    return ax
end

# Add graphics objects to the axes.
function _addchildren!(ax::ChebAxes, hs::AbstractVector)
    append!(ax.children, hs)
    return hs
end

# Name of an axes property (case-insensitive, unambiguous prefixes allowed).
function _axpropname(ax::ChebAxes, name)
    return _mresolveprop(String.(collect(propertynames(ax.props))), _mstr(name), "axes")
end

"""
    _axset!(ax, name, value, ...)

MATLAB `set(gca, name, value, ...)`.  Setting `XLim`/`YLim`/`ZLim` also sets
the corresponding mode to `"manual"` (as MATLAB does).
"""
function _axset!(ax::ChebAxes, args...)
    length(args) % 2 == 0 ||
        cheb_error("MATLAB:class:BadParamValuePairs", "Invalid parameter/value pair arguments.")
    for k in 1:2:length(args)
        p = _axpropname(ax, args[k])
        v = args[k+1]
        if p in ("XLim", "YLim", "ZLim")
            v = Float64.(collect(vec(v)))
            (length(v) == 2 && (v[2] > v[1] || v[2] == Inf)) ||
                cheb_error("MATLAB:hg:shaped_arrays:LimitsPredicate",
                           "Value must be a 1x2 vector of numeric type in which the " *
                           "second element is greater than the first element or is Inf.")
            setproperty!(ax.props, Symbol(p), v)
            setproperty!(ax.props, Symbol(p * "Mode"), "manual")
        elseif p in ("XScale", "YScale", "ZScale", "XLimMode", "YLimMode", "ZLimMode",
                     "XDir", "YDir", "ZDir", "NextPlot", "Visible", "XGrid", "YGrid",
                     "ZGrid", "DataAspectRatioMode", "PlotBoxAspectRatioMode", "CLimMode")
            setproperty!(ax.props, Symbol(p), lowercase(_mstr(v)))
        elseif p == "DataAspectRatio" || p == "PlotBoxAspectRatio"
            setproperty!(ax.props, Symbol(p), Float64.(collect(vec(v))))
            setproperty!(ax.props, Symbol(p * "Mode"), "manual")
        elseif p == "CLim"
            ax.props.CLim = Float64.(collect(vec(v)))
            ax.props.CLimMode = "manual"
        elseif p == "ColorOrderIndex"
            _setCOI!(ax, v)
        else
            setproperty!(ax.props, Symbol(p), v)
        end
    end
    return ax
end

# Finite data values of the visible children along dimension `d` (:X, :Y, :Z).
function _axdatavalues(ax::ChebAxes, d::Symbol)
    vals = Float64[]
    logscale = getproperty(ax.props, Symbol(string(d) * "Scale")) == "log"
    for h in ax.children
        h.Type in ("line", "animatedline", "surface", "patch", "contour") || continue
        key = Symbol(string(d) * "Data")
        isfield(h, key) || continue
        v = getproperty(h, key)
        (v === nothing || isempty(v)) && continue
        for x in Iterators.flatten((v, getfield_default(h, :_AutoLimits, ())))
            x = real(x)
            isfinite(x) || continue
            logscale && x <= 0 && continue
            push!(vals, x)
        end
    end
    return vals
end

# Automatic axis limits.  (MATLAB R2025a uses 'tickaligned' limits, which round
# outwards to tick values in some cases; here the tight data range is used.)
function _axautolim(ax::ChebAxes, d::Symbol)
    vals = _axdatavalues(ax, d)
    isempty(vals) && return [0.0, 1.0]
    lo, hi = minimum(vals), maximum(vals)
    if lo == hi
        if getproperty(ax.props, Symbol(string(d) * "Scale")) == "log"
            return [lo / 10, hi * 10]
        end
        return [lo - 1, hi + 1]
    end
    return [lo, hi]
end

# Automatic color limits use all visible objects with scaled color data.
function _axautoclim(ax::ChebAxes)
    lo, hi = Inf, -Inf
    for h in ax.children
        isfield(h, :Visible) && h.Visible == "off" && continue
        isfield(h, :CDataMapping) && h.CDataMapping == "direct" && continue
        C = if h.Type == "contour"
            getfield_default(h, :_FromSphereFun, false) ? h.ZData : h.LevelList
        else
            getfield_default(h, :CData, nothing)
        end
        (C === nothing || _isrgbdata(C)) && continue
        for c in C
            isfinite(c) || continue
            lo = min(lo, c)
            hi = max(hi, c)
        end
    end
    lo > hi && return [0.0, 1.0]
    return lo == hi ? [lo - 1, hi + 1] : [lo, hi]
end

"""
    get(ax::ChebAxes, name)

MATLAB `get(gca, name)` for a `ChebAxes` (case-insensitive property names).
`XLim`, `YLim` and `ZLim` in `"auto"` mode are computed from the data (tight
limits).  `"Children"` returns the graphics objects newest first, as MATLAB.
`"ColorOrderIndex"` is in `1:7`.
"""
function get(ax::ChebAxes, name::Union{Symbol,AbstractString})
    s = lowercase(_mstr(name))
    s == "children" && return reverse(ax.children)
    p = _axpropname(ax, name)
    if p in ("XLim", "YLim", "ZLim")
        d = Symbol(p[1:1])
        mode = getproperty(ax.props, Symbol(p * "Mode"))
        return mode == "manual" ? copy(getproperty(ax.props, Symbol(p))) : _axautolim(ax, d)
    elseif p == "CLim"
        return ax.props.CLimMode == "manual" ? copy(ax.props.CLim) : _axautoclim(ax)
    elseif p == "ColorOrderIndex"
        return mod(ax.props.ColorOrderIndex - 1, size(_MATLAB_COLORORDER, 1)) + 1
    end
    return getproperty(ax.props, Symbol(p))
end

# --------------------------------------------------- graphics properties ----

function _mresolveprop(names::AbstractVector{String}, name::AbstractString, kind)
    lname = lowercase(name)
    for n in names
        lowercase(n) == lname && return n
    end
    matches = [n for n in names if startswith(lowercase(n), lname)]
    if length(matches) == 1
        return matches[1]
    elseif isempty(matches)
        cheb_error("MATLAB:hg:InvalidProperty",
                   "Unrecognized property $name for class $kind.")
    else
        cheb_error("MATLAB:hg:AmbiguousProperty",
                   "Ambiguous $kind property: '$name'.")
    end
end

_gpropname(h::MStruct, name) = _mresolveprop(_GPROPS[h.Type], _mstr(name), h.Type)

"""
    _mcolor(c)

A MATLAB colour specification as stored by MATLAB graphics: an RGB vector
(`[r, g, b]`) for `'r'`, `"red"`, `"#FF0000"`, `[1 0 0]`, ..., or one of the
strings `"none"`, `"auto"`, `"flat"`, `"interp"`.
"""
function _mcolor(c)
    if c isa AbstractArray{<:Real}
        length(c) == 3 || cheb_error("MATLAB:hg:ColorSpec_InvalidColorSpec",
                                     "Color value must be a 3 element vector.")
        return Float64.(collect(vec(c)))
    end
    _isstr(c) || cheb_error("MATLAB:hg:ColorSpec_InvalidColorSpec", "Invalid color specification.")
    s = lowercase(_mstr(c))
    if length(s) == 1 && haskey(_MATLAB_COLORCHARS, s[1])
        return copy(_MATLAB_COLORCHARS[s[1]])
    elseif haskey(_MATLAB_COLORNAMES, s)
        return copy(_MATLAB_COLORCHARS[_MATLAB_COLORNAMES[s]])
    elseif s in ("none", "auto", "flat", "interp", "texturemap")
        return s
    elseif startswith(s, "#") && (length(s) == 7 || length(s) == 4)
        hex = length(s) == 7 ? s[2:end] : join(ch^2 for ch in s[2:end])
        return [parse(Int, hex[1:2]; base = 16), parse(Int, hex[3:4]; base = 16),
                parse(Int, hex[5:6]; base = 16)] ./ 255
    end
    cheb_error("MATLAB:hg:ColorSpec_InvalidColorSpec", "Invalid color specification '$s'.")
end

function _mmarker(m)
    s = _mstr(m)
    haskey(_MATLAB_MARKERS, s) && return _MATLAB_MARKERS[s]
    s = lowercase(s)
    haskey(_MATLAB_MARKERS, s) && return _MATLAB_MARKERS[s]
    cheb_error("MATLAB:datatypes:InvalidEnumValueFor",
               "'$s' is not a valid value for Marker.")
end

function _mlinestyle(l)
    s = lowercase(_mstr(l))
    s in _MATLAB_LINESTYLES && return s
    cheb_error("MATLAB:datatypes:InvalidEnumValueFor",
               "'$s' is not a valid value for LineStyle.")
end

# Normalise a property value as MATLAB stores it.
function _gpropvalue(p::AbstractString, v)
    if p in ("Color", "MarkerEdgeColor", "MarkerFaceColor", "FaceColor", "EdgeColor",
             "LineColor")
        return _mcolor(v)
    elseif p == "LineStyle"
        return _mlinestyle(v)
    elseif p == "Marker"
        return _mmarker(v)
    elseif p in ("LineWidth", "MarkerSize", "HeadLength", "HeadWidth", "FontSize", "Rotation")
        return Float64(v)
    elseif p in ("FaceAlpha", "EdgeAlpha")
        return v isa Real ? Float64(v) : lowercase(_mstr(v))
    elseif p in ("Visible", "HandleVisibility", "MeshStyle", "AutoScale", "ShowArrowHead",
                 "ShowText", "Clipping")
        v isa Bool && return v ? "on" : "off"
        return lowercase(_mstr(v))
    elseif p == "AlphaDataMapping"
        return _menumvalue(v, ("none", "direct", "scaled"), p)
    elseif p == "CData" && _isrgbdata(v)
        return collect(v)
    elseif p in ("XData", "YData", "ZData", "CData", "Position")
        return v isa Number ? [float(v)] : float.(collect(v))
    elseif p == "HorizontalAlignment"
        return _menumvalue(v, ("left", "center", "right"), p)
    elseif p == "VerticalAlignment"
        return _menumvalue(v, ("middle", "top", "bottom", "baseline", "cap"), p)
    end
    return _mstr(v)
end

# MATLAB enumerated property values (unambiguous prefixes allowed).
function _menumvalue(v, choices, p)
    s = lowercase(_mstr(v))
    s in choices && return s
    m = [c for c in choices if startswith(c, s)]
    length(m) == 1 && return m[1]
    cheb_error("MATLAB:datatypes:InvalidEnumValueFor", "'$s' is not a valid value for $p.")
end

"""
    _mset!(h, name, value, ...)

MATLAB `set(h, name, value, ...)` for one graphics object or a vector of them
(case-insensitive property names; unambiguous prefixes like `'linew'` are
accepted, as in MATLAB).
"""
function _mset!(h::MStruct, args...)
    length(args) % 2 == 0 ||
        cheb_error("MATLAB:class:BadParamValuePairs", "Invalid parameter/value pair arguments.")
    for k in 1:2:length(args)
        p = _gpropname(h, args[k])
        v = _gpropvalue(p, args[k+1])
        setproperty!(h, Symbol(p), v)
        if p == "Color" && isfield(h, :_ColorIndex)
            h._ColorIndex = 0     # no longer an automatic (ColorOrder) colour
        end
    end
    return h
end
function _mset!(hs::AbstractVector, args...)
    for h in hs
        _mset!(h, args...)
    end
    return hs
end

"""`_mget(h, name)`: MATLAB `get(h, name)` for a graphics object."""
_mget(h::MStruct, name) = getproperty(h, Symbol(_gpropname(h, name)))

# -------------------------------------------------------------- LineSpec -----

"""
    _parseLineSpec(s)

Parse a MATLAB LineSpec string (`'r--o'`, `'.-'`, `'om'`, ...).  Returns
`(linestyle, marker, color)` (each `nothing` if absent), or `nothing` if `s` is
not a valid LineSpec.
"""
function _parseLineSpec(s)
    _isstr(s) || return nothing
    s = _mstr(s)
    ls = nothing; mk = nothing; col = nothing
    chars = collect(s)
    i = 1
    n = length(chars)
    while i <= n
        c = chars[i]
        if c == '-'
            if i < n && chars[i+1] == '-'
                tok = "--"; i += 2
            elseif i < n && chars[i+1] == '.'
                tok = "-."; i += 2
            else
                tok = "-"; i += 1
            end
            ls === nothing || return nothing
            ls = tok
        elseif c == ':'
            ls === nothing || return nothing
            ls = ":"; i += 1
        elseif c in "o+*.x_|sd^v<>ph"
            mk === nothing || return nothing
            mk = _MATLAB_MARKERS[string(c)]; i += 1
        elseif c in "rgbcmykw"
            col === nothing || return nothing
            col = copy(_MATLAB_COLORCHARS[c]); i += 1
        else
            return nothing
        end
    end
    return (ls, mk, col)
end

# ----------------------------------------------------------- plot / plot3 ---

# Split numeric plot data into the column pairs (triples) MATLAB plots.
function _mplotpairs(X, Y)
    (isempty(X) || isempty(Y)) && return Tuple{Vector{Float64},Vector{Float64}}[]
    X = _mreal(_numarr(X))
    Y = _mreal(_numarr(Y))
    if _misvector(X) && _misvector(Y) && length(X) == length(Y)
        return [(vec(X), vec(Y))]
    end
    Xm = X isa AbstractVector ? reshape(X, :, 1) : X
    Ym = Y isa AbstractVector ? reshape(Y, :, 1) : Y
    if _misvector(Xm)
        x = vec(Xm)
        if length(x) == size(Ym, 1)
            return [(x, Ym[:, j]) for j in 1:size(Ym, 2)]
        elseif length(x) == size(Ym, 2)
            return [(x, Ym[i, :]) for i in 1:size(Ym, 1)]
        elseif length(Ym) == 1
            # (a vector against a scalar: one line per point)
            return [([x[j]], [Ym[1]]) for j in eachindex(x)]
        end
    elseif _misvector(Ym)
        y = vec(Ym)
        if length(y) == size(Xm, 1)
            return [(Xm[:, j], y) for j in 1:size(Xm, 2)]
        elseif length(y) == size(Xm, 2)
            return [(Xm[i, :], y) for i in 1:size(Xm, 1)]
        end
    elseif size(Xm) == size(Ym)
        return [(Xm[:, j], Ym[:, j]) for j in 1:size(Xm, 2)]
    end
    cheb_error("MATLAB:plot:SizeMismatch", "Vectors must be the same length.")
end

function _mplottriples(X, Y, Z)
    (isempty(X) || isempty(Y) || isempty(Z)) &&
        return Tuple{Vector{Float64},Vector{Float64},Vector{Float64}}[]
    X = _mreal(_numarr(X)); Y = _mreal(_numarr(Y)); Z = _mreal(_numarr(Z))
    if _misvector(X) && _misvector(Y) && _misvector(Z) && length(X) == length(Y) == length(Z)
        return [(vec(X), vec(Y), vec(Z))]
    end
    Ms = [A isa AbstractVector ? reshape(A, :, 1) : A for A in (X, Y, Z)]
    ncol = maximum(_misvector(M) ? 1 : size(M, 2) for M in Ms)
    nrow = maximum(_misvector(M) ? length(M) : size(M, 1) for M in Ms)
    cols = map(Ms) do M
        if _misvector(M)
            length(M) == nrow || cheb_error("MATLAB:plot3:SizeMismatch",
                                            "Vectors must be the same length.")
            return [vec(M) for _ in 1:ncol]
        end
        size(M) == (nrow, ncol) || cheb_error("MATLAB:plot3:SizeMismatch",
                                              "Matrix dimensions must agree.")
        return [M[:, j] for j in 1:ncol]
    end
    return [(cols[1][j], cols[2][j], cols[3][j]) for j in 1:ncol]
end

# A new line object with MATLAB's default properties.
function _mnewline(ax::ChebAxes, x, y, z, spec)
    ls, mk, col = spec === nothing ? (nothing, nothing, nothing) : spec
    ci = ax.props.ColorOrderIndex
    if col === nothing
        nco = size(_MATLAB_COLORORDER, 1)
        color = _MATLAB_COLORORDER[mod(ci - 1, nco) + 1, :]
        autoidx = ci
    else
        color = col
        autoidx = 0
    end
    if col === nothing || !ax.props._COIManual
        ax.props.ColorOrderIndex = ci + 1
    end
    linestyle = ls !== nothing ? ls : (mk !== nothing ? "none" : "-")
    return _gobject("line"; XData = collect(Float64, x), YData = collect(Float64, y),
                    ZData = z === nothing ? Float64[] : collect(Float64, z),
                    Color = color, LineStyle = linestyle, LineWidth = 0.5,
                    Marker = mk === nothing ? "none" : mk, MarkerSize = 6.0,
                    MarkerEdgeColor = "auto", MarkerFaceColor = "none",
                    DisplayName = "", Visible = "on", HandleVisibility = "on",
                    _ColorIndex = autoidx)
end

"""
    _mplot!(ax, args...; dim3=false)

MATLAB built-in `plot(args...)` (or `plot3` with `dim3=true`) on the axes
`ax`: `(X, Y[, LineSpec])` groups (or `Y[, LineSpec]`) followed by
name-value pairs.  Returns the vector of new line objects.
"""
function _mplot!(ax::ChebAxes, args...; dim3::Bool = false)
    args = collect(Any, args)
    groups = []
    i = 1
    n = length(args)
    while i <= n && _isnumarg(args[i])
        if dim3
            i + 2 <= n && _isnumarg(args[i+1]) && _isnumarg(args[i+2]) ||
                cheb_error("MATLAB:plot3:NotEnoughInputs", "Not enough input arguments.")
            data = (args[i], args[i+1], args[i+2])
            i += 3
        elseif i < n && _isnumarg(args[i+1])
            data = (args[i], args[i+1])
            i += 2
        else
            Y = args[i]
            i += 1
            Yn = _numarr(Y)
            if !isempty(Yn) && !isreal(Yn)
                data = (real.(Yn), imag.(Yn))
            elseif _misvector(Yn)
                data = (collect(1.0:length(Yn)), vec(Yn))
            else
                data = (collect(1.0:size(Yn, 1)), Yn)
            end
        end
        spec = nothing
        if i <= n && _isstr(args[i])
            spec = _parseLineSpec(args[i])
            spec === nothing || (i += 1)
        end
        push!(groups, (data, spec))
    end
    nv = args[i:end]
    if isodd(length(nv))
        cheb_error("MATLAB:plot:InvalidFirstInput", "Invalid data argument.")
    end
    _newplot!(ax)
    hs = MStruct[]
    for (data, spec) in groups
        if dim3
            for (x, y, z) in _mplottriples(data...)
                push!(hs, _mnewline(ax, x, y, z, spec))
            end
        else
            for (x, y) in _mplotpairs(data...)
                push!(hs, _mnewline(ax, x, y, nothing, spec))
            end
        end
    end
    isempty(nv) || _mset!(hs, nv...)
    _addchildren!(ax, hs)
    if dim3 && ax.props.NextPlot == "replace"
        ax.props.View = [-37.5, 30.0]
    end
    return hs
end

# ------------------------------------------------- surfaces, patches, ... ---

# MATLAB surf / mesh / surfc: `kind` is "surf" or "mesh".
function _msurface!(ax::ChebAxes, kind::AbstractString, args...; lowlevel::Bool = false)
    args = collect(Any, args)
    nnum = 0
    while nnum < length(args) && _isnumarg(args[nnum+1])
        nnum += 1
    end
    nums = args[1:nnum]
    nv = args[nnum+1:end]
    if nnum == 1
        Z = _numarr(nums[1])
        X = collect(1.0:size(Z, 2)); Y = collect(1.0:size(Z, 1)); C = Z
    elseif nnum == 3
        X, Y, Z = _numarr.(nums); C = Z
        _msurfcheck(X, Y, Z)
    elseif nnum == 4
        X, Y, Z = _numarr.(nums[1:3])
        C = _isrgbdata(nums[4]) ? collect(nums[4]) : _numarr(nums[4])
        _msurfcheck(X, Y, Z)
    else
        cheb_error("MATLAB:surf:InvalidInputs", "Invalid number of numeric inputs to $kind.")
    end
    wasHold = ishold(ax) || lowlevel
    lowlevel || _newplot!(ax)
    h = _gobject("surface"; XData = _mreal(X), YData = _mreal(Y), ZData = _mreal(Z),
                 CData = _mreal(C),
                 FaceColor = kind == "mesh" ? [1.0, 1.0, 1.0] : "flat",
                 EdgeColor = kind == "mesh" ? "flat" : copy(_MATLAB_SURF_EDGECOLOR),
                 FaceAlpha = 1.0, EdgeAlpha = 1.0, AlphaDataMapping = "scaled",
                 LineStyle = "-", LineWidth = 0.5,
                 Marker = "none", MarkerSize = 6.0, MeshStyle = "both",
                 DisplayName = "", Visible = "on", HandleVisibility = "on")
    isempty(nv) || _mset!(h, nv...)
    _addchildren!(ax, [h])
    if !wasHold
        ax.props.View = [-37.5, 30.0]
        ax.props.XGrid = ax.props.YGrid = ax.props.ZGrid = "on"
    end
    return h
end

# MATLAB surf(X, Y, Z): X and Y are vectors (length(X) = size(Z, 2),
# length(Y) = size(Z, 1)) or matrices of the size of Z.
function _msurfcheck(X, Y, Z)
    okx = _misvector(X) ? length(X) == size(Z, 2) : size(X) == size(Z)
    oky = _misvector(Y) ? length(Y) == size(Z, 1) : size(Y) == size(Z)
    (okx && oky) || cheb_error("MATLAB:surface:DataDimensionsMismatch",
                               "Data dimensions must agree.")
end

# MATLAB comet(x, y, p) / comet3(x, y, z, p): the final state of the
# animation: a head marker at the last point, the 'body' (the last
# max(1, ceil(p*m)) points) and the 'tail' (the whole curve), with the axis
# limits fixed to the data range.
function _mcomet!(ax::ChebAxes, x, y, z, p)
    x = vec(_mreal(_numarr(x))); y = vec(_mreal(_numarr(y)))
    dim3 = z !== nothing
    dim3 && (z = vec(_mreal(_numarr(z))))
    m = length(x)
    _newplot!(ax)
    lims(v) = (w = filter(isfinite, v); [minimum(w), maximum(w)])
    _axset!(ax, "XLim", lims(x), "YLim", lims(y))
    dim3 && _axset!(ax, "ZLim", lims(z))
    k = max(1, ceil(Int, p * m))
    head = _mnewline(ax, x[end:end], y[end:end], dim3 ? z[end:end] : nothing,
                     (dim3 ? "-" : "none", "o", nothing))
    body = _mnewline(ax, x[m-k+1:m], y[m-k+1:m], dim3 ? z[m-k+1:m] : nothing, nothing)
    tail = _mnewline(ax, x, y, dim3 ? z : nothing, nothing)
    body.Type = "animatedline"
    tail.Type = "animatedline"
    hs = [head, body, tail]
    _addchildren!(ax, hs)
    dim3 && (ax.props.View = [-37.5, 30.0])
    return hs
end

# MATLAB surfc: a surface and a contour plot beneath it.
function _msurfc!(ax::ChebAxes, args...)
    h = _msurface!(ax, "surf", args...)
    c = _gobject("contour"; XData = h.XData, YData = h.YData, ZData = h.ZData,
                 LevelList = Float64[], LineStyle = "-", LineWidth = 0.5,
                 LineColor = "flat", ZLocation = "zmin", DisplayName = "",
                 Visible = "on", HandleVisibility = "on", _FromSurfc = true)
    _addchildren!(ax, [c])
    return [h, c]
end

# MATLAB shading: applies to all surfaces (and patches) of the axes.
function _mshading!(ax::ChebAxes, mode::AbstractString)
    for h in ax.children
        h.Type in ("surface", "patch") || continue
        if mode == "interp"
            h.FaceColor = "interp"; h.EdgeColor = "none"
        elseif mode == "flat"
            h.FaceColor = "flat"; h.EdgeColor = "none"
        elseif mode == "faceted"
            h.FaceColor = "flat"; h.EdgeColor = copy(_MATLAB_SURF_EDGECOLOR)
        end
    end
    return ax
end

# MATLAB fill(X1, Y1, C1, X2, Y2, C2, ..., name, value, ...): patch objects.
function _mfill!(ax::ChebAxes, args...)
    args = collect(Any, args)
    triples = []
    i = 1
    while i + 2 <= length(args) && _isnumarg(args[i]) && _isnumarg(args[i+1]) &&
            (_isstr(args[i+2]) || _isnumarg(args[i+2]))
        push!(triples, (args[i], args[i+1], args[i+2]))
        i += 3
    end
    isempty(triples) && cheb_error("MATLAB:fill:NotEnoughInputs", "Not enough input arguments.")
    nv = args[i:end]
    _newplot!(ax)
    hs = MStruct[]
    for (X, Y, C) in triples
        for (x, y) in _mplotpairs(X, Y)
            fc = _isstr(C) || (C isa AbstractArray && length(C) == 3) ? _mcolor(C) : "flat"
            push!(hs, _gobject("patch"; XData = x, YData = y, ZData = Float64[],
                               CData = _isstr(C) ? Float64[] : float.(collect(C)),
                               FaceColor = fc, EdgeColor = copy(_MATLAB_SURF_EDGECOLOR),
                               FaceAlpha = 1.0, EdgeAlpha = 1.0, LineStyle = "-",
                               LineWidth = 0.5, Marker = "none", MarkerSize = 6.0,
                               DisplayName = "", Visible = "on",
                               HandleVisibility = "on"))
        end
    end
    isempty(nv) || _mset!(hs, nv...)
    _addchildren!(ax, hs)
    return hs
end

# MATLAB text(x, y, [z,] strings, name, value, ...): one text object per point.
function _mtext!(ax::ChebAxes, args...)
    args = collect(Any, args)
    nnum = 0
    while nnum < length(args) && _isnumarg(args[nnum+1])
        nnum += 1
    end
    coords = [vec(_numarr(a)) for a in args[1:nnum]]
    strs = args[nnum+1]
    nv = args[nnum+2:end]
    npts = length(coords[1])
    strs = strs isa AbstractVector ? [_mstr(s) for s in strs] : fill(_mstr(strs), npts)
    hs = MStruct[]
    for k in 1:npts
        pos = [c[k] for c in coords]
        length(pos) == 2 && push!(pos, 0.0)
        push!(hs, _gobject("text"; Position = pos, String = strs[k], FontSize = 10.0,
                           FontName = "Helvetica", FontWeight = "normal",
                           HorizontalAlignment = "left", VerticalAlignment = "middle",
                           Rotation = 0.0, Color = [0.0, 0.0, 0.0], Visible = "on",
                           HandleVisibility = "on"))
    end
    for h in hs
        isempty(nv) || _mset!(h, nv...)
    end
    _addchildren!(ax, hs)
    return hs
end

# MATLAB annotation('arrow') parented to the axes (as used by ARROWPLOT).
function _marrow!(ax::ChebAxes, args...)
    h = _gobject("arrowshape"; Position = [0.0, 0.0, 0.0, 0.0], HeadLength = 10.0,
                 HeadWidth = 10.0, HeadStyle = "vback2", Color = [0.0, 0.0, 0.0],
                 LineStyle = "-", LineWidth = 0.5, Visible = "on", Units = "data")
    isempty(args) || _mset!(h, args...)
    _addchildren!(ax, [h])
    return h
end

# MATLAB built-in semilogy / semilogx / loglog: PLOT, and (unless hold is on)
# logarithmic axis scales.
function _msemilogy!(ax::ChebAxes, args...)
    held = ishold(ax)
    hs = _mplot!(ax, args...)
    held || _axset!(ax, "YScale", "log")
    return hs
end

# MATLAB title(ax, str), xlabel, ylabel, zlabel.
_mtitle!(ax::ChebAxes, str) = (ax.props.Title = _mstr(str); ax)
_mxlabel!(ax::ChebAxes, str) = (ax.props.XLabel = _mstr(str); ax)
_mylabel!(ax::ChebAxes, str) = (ax.props.YLabel = _mstr(str); ax)
_mzlabel!(ax::ChebAxes, str) = (ax.props.ZLabel = _mstr(str); ax)

# MATLAB grid(ax, 'on' / 'off').
function _mgrid!(ax::ChebAxes, state = "on")
    v = lowercase(_mstr(state))
    ax.props.XGrid = ax.props.YGrid = ax.props.ZGrid = v
    return ax
end
